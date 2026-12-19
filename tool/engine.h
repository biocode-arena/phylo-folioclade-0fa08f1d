#pragma once
#include "kernel.h"

struct Edge {int a,b;};
struct Scratch {
    vector<Profile> data;
    int len=0;
    V *at(int i) {
        if(i>=(int)data.size()) data.resize(i+1);
        if(data[i].empty()) data[i].resize(len);
        return data[i].data();
    }
};

template<int S,int R> struct Engine : Kernel<S,R> {
    using K=Kernel<S,R>;
    using typename K::Mat;
    using K::model; using K::sz; using K::blocks; using K::M;
    using K::combine; using K::product; using K::tip; using K::spectral;
    using K::scoreAt; using K::optimize; using K::weights;
    Tree &tree;
    int n;
    vector<Node> &g;
    vector<Edge> edges;
    vector<vector<Edge>> waves,up;
    vector<Profile> msg;
    vector<double> offsets;
    vector<Scratch> pool;
    using TM=typename K::TM;
    vector<TM> transitions;
    vector<const TM*> bySlot;
    vector<vector<double>> scaling;
    Engine(Tree &target,const Patterns &p,const Alignment &a):K(p,a),tree(target),n(target.n),g(target.g),msg(4*n-6),offsets(4*n-6),pool(omp_get_max_threads()) {
        for(auto &w:pool) w.len=sz;
        order();
        #pragma omp parallel for schedule(static)
        for(int i=0;i<(int)msg.size();i++) msg[i].resize(sz);
    }
    Scratch &workspace() {return pool[omp_get_thread_num()];}
    void order() {
        edges.clear();
        waves.clear(); up.clear();
        for(int v:g[n].v) edges.push_back({v,n});
        for(int i=0;i<(int)edges.size();i++) {
            auto [v,p]=edges[i];
            if(v>=n) for(int w:g[v].v) if(w!=p) edges.push_back({w,v});
        }
        // Schedule each message at the first level where both of
        // its inputs are ready. Opposite directions can overlap.
        vector<int> when(msg.size());
        auto schedule=[&](int a,int b,bool inward) {
            int level=0;
            if(a>=n) {
                auto [x,y]=other(a,b);
                level=1+max(when[slot(x,a)],when[slot(y,a)]);
            }
            when[slot(a,b)]=level;
            if(level>=(int)waves.size()) waves.resize(level+1);
            waves[level].push_back({a,b});
            if(inward) {
                if(level>=(int)up.size()) up.resize(level+1);
                up[level].push_back({a,b});
            }
        };
        for(int i=int(edges.size())-1;i>=0;i--) schedule(edges[i].a,edges[i].b,true);
        for(auto t:edges) schedule(t.b,t.a,false);
    }
    int slot(int a,int b) const {return a<n?a:n+3*(a-n)+g[a].index(b);}
    const V *in(int a,int b) const {return msg[slot(a,b)].data();}
    array<int,2> other(int a,int b) const {
        int i=g[a].index(b);
        return {g[a].v[(i+1)%3],g[a].v[(i+2)%3]};
    }
    void raw(int a,int b,V *out) const {
        if(a<n) tip(a,out);
        else {
            auto [x,y]=other(a,b);
            product(in(x,a),in(y,a),out);
        }
    }
    void send(int a,int b) {
        int ix=slot(a,b);
        double len=tree.length(a,b);
        if(a<n) {
            tip(a,msg[ix].data(),len);
            offsets[ix]=0;
        } else {
            auto [x,y]=other(a,b);
            int i=slot(x,a), j=slot(y,a);
            offsets[ix]=offsets[i]+offsets[j]+combine(msg[i].data(),msg[j].data(),len,msg[ix].data());
        }
    }
    // For longer alignments split by pattern instead of node. Each
    // slice can traverse the tree without waiting at each level.
    void updateSlices(bool both,int slices) {
        const auto &schedule=both?waves:up;
        if(transitions.empty()) {
            transitions.resize(edges.size());
            bySlot.resize(msg.size());
            scaling.resize(slices,vector<double>(msg.size()));
        }
        #pragma omp parallel
        {
            #pragma omp for
            for(int i=0;i<(int)edges.size();i++) {
                auto [a,b]=edges[i];
                model.transition(tree.length(a,b),transitions[i]);
                bySlot[slot(a,b)]=bySlot[slot(b,a)]=&transitions[i];
            }
            #pragma omp for
            for(int s=0;s<slices;s++) {
                int first=s*blocks/slices, last=(s+1)*blocks/slices;
                auto &scale=scaling[s];
                for(auto &row:schedule) for(auto [a,b]:row) {
                    int k=slot(a,b);
                    if(a<n) {
                        this->tipRange(a,msg[k].data(),*bySlot[k],first,last);
                        scale[k]=0;
                    } else {
                        auto [x,y]=other(a,b);
                        int i=slot(x,a),j=slot(y,a);
                        double diff=this->rangeProduct(msg[i].data(),msg[j].data(),*bySlot[k],msg[k].data(),first,last);
                        scale[k]=scale[i]+scale[j]+diff;
                    }
                }
            }
        }
        for(int i=0;i<(int)msg.size();i++) {
            double sum=0;
            for(auto &part:scaling) sum+=part[i];
            offsets[i]=sum;
        }
    }
    void update(bool both=true) {
        int workers=pool.size();
        if(workers>1 && blocks>=workers*12 && edges.size()*sizeof(TM)<(128u<<20)) {
            updateSlices(both,workers);
            return;
        }
        const auto &schedule=both?waves:up;
        #pragma omp parallel
        {
            for(auto &row:schedule) {
                #pragma omp for schedule(static)
                for(int k=0;k<(int)row.size();k++) send(row[k].a,row[k].b);
            }
        }
    }
    double logL() {
        int x=g[n].v[0],y=g[n].v[1],z=g[n].v[2];
        const V *a=in(x,n),*b=in(y,n),*c=in(z,n);
        double ll=-(offsets[slot(x,n)]+offsets[slot(y,n)]+offsets[slot(z,n)]);
        for(int i=0;i<blocks;i++,a+=M,b+=M,c+=M) {
            V f{};
            for(int k=0;k<M;k++) f+=a[k]*b[k]*c[k]*model.pi[k%S];
            f=positive(f/R);
            for(int j=0;j<4;j++) ll+=weights[i][j]*log(f[j]);
        }
        return ll;
    }
    void smooth(double damping=.85,int steps=6) {
        vector<double> next(edges.size());
        #pragma omp parallel for schedule(dynamic,2)
        for(int i=0;i<(int)edges.size();i++) {
            auto [a,b]=edges[i];
            Scratch &w=workspace();
            V *x=w.at(0),*y=w.at(1),*z=w.at(2);
            raw(a,b,x);raw(b,a,y);
            spectral(x,y,z);
            double t=tree.length(a,b);
            double u=optimize(z,t,steps,false).t;
            next[i]=clamp(t+damping*(u-t),minLen,maxLen);
        }
        for(int i=0;i<(int)edges.size();i++) tree.setlen(edges[i].a,edges[i].b,next[i]);
        update();
    }
    double shape(double span) {
        double a=model.alpha;
        double prev=logL();
        double best=prev,opt=a;
        double l[2];
        for(int i=0;i<2;i++) {
            double m=clamp(a*exp(i?span:-span),.065,30.);
            model.setGamma(m);update(false);
            l[i]=logL();
            if(l[i]>best){best=l[i];opt=m;}
        }
        double curv=2*prev-l[0]-l[1];
        if(curv>0) {
            double dx=(l[1]-l[0])*.5/curv;
            if(abs(dx)<1.2 && abs(dx)>.01) {
                double m=clamp(a*exp(dx*span),.065,30.);
                model.setGamma(m);update(false);
                if(logL()>best) opt=m;
            }
        }
        model.setGamma(opt);
        update();
        return abs(log(opt/a));
    }
};
