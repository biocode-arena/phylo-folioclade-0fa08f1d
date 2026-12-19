#pragma once
#include "engine.h"

// One expectation step for the continuous-time reversible chain.
// Frechet derivatives of exp(Qt) give posterior dwell times and
// expected transition counts integrated over the whole branch.
template<int S> struct Relaxation {
    array<array<double,S>,S> prev{};
    double speed=1.4;
};

template<int S,int R>
double estimate(Engine<S,R> &e,Relaxation<S> &history,bool shapeNext) {
    using K=Kernel<S,R>;
    using Mat=typename K::Mat;
    constexpr int M=S*R;
    auto &m=e.model;
    vector<Mat> derivatives(e.edges.size());
    vector<double> lengths(e.edges.size());
    #pragma omp parallel for schedule(dynamic,2)
    for(int edge=0;edge<(int)e.edges.size();edge++) {
        auto [a,b]=e.edges[edge];
        Scratch &work=e.workspace();
        V *x=work.at(0), *y=work.at(1), *z=work.at(2);
        e.raw(a,b,x); e.raw(b,a,y);
        double t=e.tree.length(a,b);
        double ev[M];
        for(int k=0;k<M;k++) ev[k]=exp(t*m.rate[k/S]*m.eig[k%S]);
        V sums[R][S][S]{};
        for(int c=0;c<e.blocks;c++,x+=M,y+=M) {
            V f[M],g[M],prob{};
            for(int r=0;r<M;r+=S) {
                K::transform(x+r,m.proj,f+r);
                K::transform(y+r,m.proj,g+r);
            }
            for(int k=0;k<M;k++) {
                z[c*M+k]=f[k]*g[k];
                prob+=z[c*M+k]*ev[k];
            }
            V inv=e.weights[c]/positive(prob);
            for(int r=0;r<R;r++) for(int i=0;i<S;i++) {
                V factor=f[r*S+i]*inv;
                for(int j=0;j<S;j++) sums[r][i][j]+=factor*g[r*S+j];
            }
        }
        double now=e.optimize(z,t,6,false).t;
        lengths[edge]=clamp(.2*t+.8*now,minLen,maxLen);
        Mat &d=derivatives[edge];
        for(int r=0;r<R;r++) for(int i=0;i<S;i++) for(int j=0;j<S;j++) {
            double diff=m.eig[i]-m.eig[j];
            double h=abs(diff)<1e-8 ? t*m.rate[r]*ev[r*S+i]
                                     :(ev[r*S+i]-ev[r*S+j])/diff;
            d[i][j]+=hsum(sums[r][i][j])*h;
        }
    }
    Mat sum{},left{},d{};
    for(auto &v:derivatives) for(int i=0;i<S;i++) for(int j=0;j<S;j++) sum[i][j]+=v[i][j];
    for(int i=0;i<S;i++) for(int j=0;j<S;j++) for(int k=0;k<S;k++) left[i][j]+=m.u[i][k]*sum[k][j];
    for(int i=0;i<S;i++) for(int j=0;j<S;j++) for(int k=0;k<S;k++) d[i][j]+=left[i][k]*m.u[j][k];
    for(int i=0;i<(int)lengths.size();i++) e.tree.setlen(e.edges[i].a,e.edges[i].b,lengths[i]);
    Mat step{};
    double mag=0,inner=0,norm=0;
    double base=1./(1.-inner_product(m.pi.begin(),m.pi.end(),m.pi.begin(),0.));
    for(int i=0;i<S;i++) for(int j=0;j<i;j++) {
        double count=(d[i][j]+d[j][i])*sqrt(m.pi[i]*m.pi[j])*m.exch[i][j];
        double exposure=d[i][i]*m.pi[j]+d[j][j]*m.pi[i];
        double prior=S==4?1.5:2.;
        double next=(max(0.,count)+prior)/(max(0.,exposure)+prior/base);
        double delta=log(next/m.exch[i][j]);
        step[i][j]=delta;
        double last=history.prev[i][j];
        mag+=delta*delta;
        inner+=delta*last;
        norm+=last*last;
    }
    // Use the change between successive EM directions to estimate
    // how far to extrapolate, with conservative caps for sparse pairs.
    double speed=history.speed;
    if(norm>1e-10) speed=clamp(speed/max(.25,1-inner/norm),1.,S==4?4.:2.2);
    history.prev=step;
    history.speed=speed;
    for(int i=0;i<S;i++) for(int j=0;j<i;j++) {
        double change=step[i][j]+clamp(step[i][j]*(speed-1.),-.65,.65);
        m.exch[j][i]=m.exch[i][j]=clamp(m.exch[i][j]*exp(change),.001,1000.);
    }
    m.decompose();
    e.update(!shapeNext);
    return sqrt(mag*2/(S*(S-1)));
}
