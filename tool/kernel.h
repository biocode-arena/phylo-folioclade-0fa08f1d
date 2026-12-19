#pragma once
#include "model.h"

using V = double __attribute__((vector_size(32)));
inline V fill4(double x) {return V{x,x,x,x};}
inline double hsum(V a) {return (a[0]+a[2])+(a[1]+a[3]);}
inline V positive(V x) {return x>1e-260?x:fill4(1e-260);}
using Profile=vector<V>;
constexpr double minLen=1.e-7,maxLen=6.;

template<int S,int R> struct Kernel {
    using Sub=Model<S,R>;
    using Mat=typename Sub::Mat;
    using TM=typename Sub::Transition;
    static constexpr int M=S*R;
    const Patterns &pat;
    int blocks,sz;
    vector<V> weights;
    Sub model;
    Kernel(const Patterns &p,const Alignment &a):pat(p),blocks((p.m+3)/4),sz(blocks*M),weights(blocks),model(a) {
        for(int i=0;i<p.m;i++) weights[i/4][i%4]=p.weight[i];
    }
    // Apply a transition to a vector of likelihoods. Each SIMD lane
    // represents one distinct site pattern.
    static inline void transform(const V * __restrict x, const Mat &p,V * __restrict y) {
        for(int i=0;i<S;i++) {
            V s=x[0]*p[i][0];
            for(int j=1;j<S;j++) s+=x[j]*p[i][j];
            y[i]=s;
        }
    }
    void tip(int id, V *y, double len=-1) const {
        TM p;
        if(len>=0) model.transition(len,p);
        else {
            for(auto &r:p) for(int i=0;i<S;i++) {r[i].fill(0);r[i][i]=1;}
        }
        tipRange(id,y,p,0,blocks);
    }
    void tipRange(int id,V *y,const TM &p,int first,int last) const {
        const char *row=pat.seq[id].data()+4*first;
        y+=first*M;
        // Table is transposed to permit contiguous reads for each state.
        constexpr int N=S==4?19:24;
        double tab[N][M];
        for(int k=0;k<M;k++) {
            for(int j=0;j<S;j++) tab[j][k]=p[k/S][k%S][j];
            tab[S][k]=1.;
            if(pat.ambiguous) for(int j=S+1;j<N;j++) {
                unsigned mask=allowedStates(S,j);
                double v=0;
                while(mask) {
                    v+=tab[__builtin_ctz(mask)][k];
                    mask&=mask-1;
                }
                tab[j][k]=v;
            }
        }
        for(int b=first;b<last;b++,row+=4,y+=M) {
            for(int k=0;k<M;k++) y[k]=V{tab[(int)row[0]][k],tab[(int)row[1]][k],tab[(int)row[2]][k],tab[(int)row[3]][k]};
        }
    }
    void push(const V *x,double len,V *y) const {
        TM p;
        model.transition(len,p);
        for(int b=0;b<blocks;b++,x+=M,y+=M)
            for(int r=0;r<R;r++) transform(x+r*S,p[r],y+r*S);
    }
    // Select a common scale for all classes at each site, preserving
    // their relative likelihoods.
    static inline bool tiny(V peak) {
        return peak[0]<0x1p-100 || peak[1]<0x1p-100 ||
               peak[2]<0x1p-100 || peak[3]<0x1p-100;
    }
    inline double rescale(V peak,V *data,int i) const {
        double scaled=0;
        while(tiny(peak)) {
            V scale=peak<0x1p-100?fill4(0x1p100):fill4(1.);
            for(int k=0;k<M;k++) data[k]*=scale;
            scaled+=hsum((peak<0x1p-100)?weights[i]:V{});
            peak*=scale;
            if(peak[0]<=0||peak[1]<=0||peak[2]<=0||peak[3]<=0) break;
        }
        return scaled;
    }
    double combine(const V *a,const V *b,double len,V *y) const {
        TM p;
        model.transition(len,p);
        return rangeProduct(a,b,p,y,0,blocks);
    }
    double rangeProduct(const V *a,const V *b,const TM &p,V *y,int first,int last) const {
        double scaled=0;
        a+=first*M; b+=first*M; y+=first*M;
        for(int i=first;i<last;i++,a+=M,b+=M,y+=M) {
            V peak{};
            for(int r=0;r<R;r++) {
                V tmp[S];
                for(int k=0;k<S;k++) {
                    tmp[k]=a[r*S+k]*b[r*S+k];
                    peak=peak>tmp[k]?peak:tmp[k];
                }
                transform(tmp,p[r],y+r*S);
            }
            if(tiny(peak)) scaled+=rescale(peak,y,i);
        }
        return scaled*(100*log(2.));
    }
    void product(const V *x,const V *y,V *z) const {
        for(int i=0;i<sz;i++) z[i]=x[i]*y[i];
    }
    // Factor one edge out of a site likelihood. Its length enters
    // only through exp(rate * eigenvalue * length).
    void spectral(const V *x,const V *y,V *z) const {
        for(int i=0;i<sz;i+=S) {
            V f[S],g[S];
            transform(x+i,model.proj,f);
            transform(y+i,model.proj,g);
            for(int k=0;k<S;k++) z[i+k]=f[k]*g[k];
        }
    }
    struct EdgeFit {double t,score;};
    template<bool score,bool derivative>
    inline double evaluate(const V *z,double t,double &grad,double &hess) const {
        double e[M],ed[M],edd[M];
        for(int k=0;k<M;k++) {
            double a=model.rate[k/S]*model.eig[k%S];
            e[k]=exp(a*t);
            if(derivative) {ed[k]=a*e[k];edd[k]=a*ed[k];}
        }
        V g{},h{};
        double ll=0;
        for(int b=0;b<blocks;b++,z+=M) {
            V f{},d{},dd{};
            for(int k=0;k<M;k++) {
                f+=z[k]*e[k];
                if(derivative) {d+=z[k]*ed[k];dd+=z[k]*edd[k];}
            }
            f=positive(f);
            if(derivative) {
                V inv=fill4(1.)/f;
                V ratio=d*inv;
                g+=weights[b]*ratio;
                h+=weights[b]*(dd*inv-ratio*ratio);
            }
            if(score) for(int j=0;j<4;j++) ll+=weights[b][j]*log(f[j]);
        }
        if(derivative) {grad=hsum(g);hess=hsum(h);}
        return ll;
    }
    double scoreAt(const V *z,double t) const {
        double d=0,h=0;
        return evaluate<true,false>(z,t,d,h);
    }
    EdgeFit optimize(const V *z,double t,int steps=6,bool score=true) const {
        double lo=minLen,hi=maxLen;
        t=clamp(t,lo,hi);
        for(int it=0;it<steps;it++) {
            double d=0,h=0;
            evaluate<false,true>(z,t,d,h);
            if(d>0) lo=t;
            else hi=t;
            if(abs(d)<1e-6 || hi-lo<1e-8) break;
            double next;
            if(h<-1e-10) next=t-d/h;
            else next=d>0?t*2+.01:t*.5;
            // When one or more changes are mandatory, the log
            // likelihood has a steep log(t) term near zero.
            if(t<.0001 && next>1.75*t && d>0 && hi>20*t) next=max(next,16*t);
            if(next<=lo && lo>minLen) next=.5*(t+lo);
            if(next>=hi && hi<maxLen) next=.5*(t+hi);
            next=clamp(next,max(lo,.25*t-.005),min(hi,3.*t+.025));
            if(abs(t-next)<1e-7+1e-4*t){t=next;break;}
            t=next;
        }
        return {t,score?scoreAt(z,t):0.};
    }
};
