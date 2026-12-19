#pragma once
#include "core.h"

// Lower regularized incomplete gamma. Use a power series below the
// transition region and a continued fraction for the upper tail.
inline double gammaP(double a,double x) {
    if(x<=0) return 0;
    double factor=exp(a*log(x)-x-lgamma(a));
    if(x<a+1) {
        double term=1/a,sum=term;
        for(int i=1;i<=500;i++) {
            term*=x/(a+i);
            sum+=term;
            if(term<sum*1e-15) break;
        }
        return sum*factor;
    }
    double b=x+1-a,c=1e200,d=1/b,s=d;
    for(int i=1;i<=500;i++) {
        double z=i*(a-i);
        b+=2; d=1/(b+z*d); c=b+z/c;
        s*=d*c;
        if(abs(d*c-1)<1e-14) break;
    }
    return 1-s*factor;
}

template<int S,int R> struct Model {
    using Mat=array<array<double,S>,S>;
    Mat exch{}, u{}, proj{};
    array<double,S> pi{},eig{};
    double alpha=0.8;
    array<double,R> rate{};
    void setGamma(double a) {
        alpha=a;
        double prev=0;
        for(int r=0;r<R-1;r++) {
            double lo=0,hi=2*a+20;
            for(int k=0;k<90;k++) {
                double m=.5*(lo+hi);
                if(gammaP(a,m)<double(r+1)/R) lo=m;
                else hi=m;
            }
            double next=gammaP(a+1,.5*(lo+hi));
            rate[r]=max(1e-6,R*(next-prev));
            prev=next;
        }
        rate[R-1]=R*(1-prev);
    }
    void decompose() {
        // Time-reversibility gives a symmetric matrix under the change
        // of coordinates by the square roots of the frequencies.
        Mat h{};
        double scale=0;
        for(int i=0;i<S;i++) {
            u[i].fill(0); u[i][i]=1;
            for(int j=0;j<S;j++) if(j!=i) {
                h[i][i]-=exch[i][j]*pi[j];
                h[i][j]=exch[i][j]*sqrt(pi[i]*pi[j]);
            }
            scale-=h[i][i]*pi[i];
        }
        for(int i=0;i<S;i++) for(int j=0;j<S;j++) {
            h[i][j]/=scale; exch[i][j]=i==j?0:exch[i][j]/scale;
        }
        // Cyclic Jacobi rotations.
        for(int pass=0;pass<60;pass++) {
            bool done=true;
            for(int i=0;i<S;i++) for(int j=i+1;j<S;j++) {
                double x=h[i][j];
                if(abs(x)<1e-14) continue;
                done=false;
                double tau=(h[j][j]-h[i][i])/(2*x);
                double t=copysign(1.,tau)/(abs(tau)+hypot(1.,tau));
                double c=1/sqrt(1+t*t),s=t*c;
                h[i][i]-=x*t; h[j][j]+=x*t;
                h[i][j]=h[j][i]=0;
                for(int k=0;k<S;k++) {
                    if(k!=i && k!=j) {
                        double a=h[k][i],b=h[k][j];
                        h[i][k]=h[k][i]=a*c-b*s;
                        h[j][k]=h[k][j]=a*s+b*c;
                    }
                    double a=u[k][i],b=u[k][j];
                    u[k][i]=a*c-b*s;u[k][j]=a*s+b*c;
                }
            }
            if(done) break;
        }
        for(int k=0;k<S;k++) {
            eig[k]=h[k][k]<-1e-12?h[k][k]:0;
            for(int i=0;i<S;i++) proj[k][i]=u[i][k]*sqrt(pi[i]);
        }
    }
    using Transition=array<Mat,R>;
    void transition(double length,Transition &p) const {
        for(int r=0;r<R;r++) {
            double e[S];
            for(int k=0;k<S;k++) e[k]=exp(length*rate[r]*eig[k]);
            for(int i=0;i<S;i++) for(int j=i;j<S;j++) {
                double x=0;
                for(int k=0;k<S;k++) x+=e[k]*proj[k][i]*proj[k][j];
                x=max(x,0.);
                p[r][i][j]=x/pi[i];
                p[r][j][i]=x/pi[j];
            }
        }
    }
    Model(const Alignment &a) {
        copy_n(a.freq.begin(),S,pi.begin());
        for(int i=0;i<S;i++) exch[i].fill(1.);
        setGamma(.8);
        decompose();
    }
};

// Count exact site patterns before budgeting space for conditional
// probabilities. Identical columns have identical likelihoods.
struct Columns {
    vector<int> rep;
    vector<double> weight,priority;
    bool ambiguous=false;
    static uint64_t mix(uint64_t z) {
        z^=z>>30; z*=0xbf58476d1ce4e5b9ULL;
        z^=z>>27; z*=0x94d049bb133111ebULL;
        return z^(z>>31);
    }
    Columns(const Alignment &a) {
        int sites=min(a.len,min(3000000,max(4096,400000000/a.n)));
        unordered_map<uint64_t,int> index;
        for(int k=0;k<sites;k++) {
            int col=k;
            if(sites<a.len) {
                int from=(int64_t(k)*a.len)/sites, to=(int64_t(k+1)*a.len)/sites;
                col=from+mix(k+1)%(to-from);
            }
            uint64_t key=14695981039346656037ULL;
            int known=0,largest=0,counts[24]{};
            for(auto &s:a.seq) {
                int c=s[col];
                key=(key^uint64_t(c))*1099511628211ULL;
                if(c!=a.states) {
                    largest=max(largest,++counts[c]);
                    known++;
                }
                ambiguous|=c>a.states;
            }
            if(known<2) continue;
            while(true) {
                auto it=index.find(key);
                if(it==index.end()) {
                    index[key]=rep.size();
                    rep.push_back(col);
                    weight.push_back(1.);
                    int minor=known-largest;
                    priority.push_back(minor==0?.1:minor==1?.4:1.);
                    break;
                }
                int p=it->second;
                bool match=true;
                for(auto &s:a.seq) if(s[rep[p]]!=s[col]) {match=false;break;}
                if(match) {weight[p]++;break;}
                key++;
            }
        }
    }
};

struct Patterns {
    int m=0;
    bool ambiguous;
    vector<double> weight;
    vector<string> seq;
    Patterns(const Alignment &a,const Columns &cols,int limit):ambiguous(cols.ambiguous),seq(a.n) {
        vector<int> use;
        int size=cols.rep.size();
        if(size<=limit) {
            use=cols.rep;
            weight=cols.weight;
        } else {
            // Fixed-size systematic probability sample, retaining
            // common patterns with certainty and upweighting inclusions
            // by inverse probability. Favor variable patterns.
            vector<int> order(size);
            iota(order.begin(),order.end(),0);
            sort(order.begin(),order.end(),[](int i,int j){
                return Columns::mix(i)<Columns::mix(j);
            });
            double low=0,high=12.;
            for(int j=0;j<50;j++) {
                double mid=(low+high)*.5;
                double num=0;
                for(int i=0;i<size;i++) num+=min(1.,cols.priority[i]*cols.weight[i]*mid);
                if(num<limit) low=mid;
                else high=mid;
            }
            double acc=.5;
            for(int i:order) {
                double prob=min(1.,cols.priority[i]*cols.weight[i]*high);
                acc+=prob;
                if(acc>=1) {
                    acc-=1;
                    use.push_back(cols.rep[i]);
                    weight.push_back(cols.weight[i]/prob);
                }
            }
        }
        m=use.size();
        for(int i=0;i<a.n;i++) {
            seq[i].reserve(m+3);
            for(int k:use) seq[i]+=a.seq[i][k];
            while(seq[i].size()%4) seq[i]+=char(a.states);
        }
    }
};
