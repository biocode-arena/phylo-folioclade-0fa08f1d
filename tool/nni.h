#pragma once
#include "engine.h"

struct Swap {
    int u,v,x,y;
    double center,gain;
};

// Compare all resolutions of one internal edge. Keep the four
// neighboring lengths fixed during this comparison. Refit them
// in the next tree-wide sweep.
template<int S,int R>
Swap alternatives(Engine<S,R> &e,int u,int v,double cutoff) {
    auto [a,b]=e.other(u,v);
    auto [c,d]=e.other(v,u);
    Scratch &w=e.workspace();
    V *left=w.at(0), *right=w.at(1), *z=w.at(2);
    const V *aa=e.in(a,u),*bb=e.in(b,u),*cc=e.in(c,v),*dd=e.in(d,v);
    auto central=[&](const V *x,const V *y,const V *t,double length) {
        e.product(aa,x,left);
        e.product(y,t,right);
        e.spectral(left,right,z);
        return e.optimize(z,length);
    };
    auto fit=central(bb,cc,dd,e.tree.length(u,v));
    if(fit.score-e.scoreAt(z,minLen)>cutoff) return {};
    double init=max(.0001,fit.t*.25);
    auto ac=central(cc,bb,dd,init);
    auto ad=central(dd,cc,bb,init);
    if(ac.score>=ad.score) return {u,v,b,c,ac.t,ac.score-fit.score};
    return {u,v,b,d,ad.t,ad.score-fit.score};
}
inline void moveNeighbor(Tree &tree,int x,int old,int now) {
    Node &g=tree.g[x];g.v[g.index(old)]=now;
}
inline void applySwap(Tree &tree,const Swap &s) {
    int u=s.u,v=s.v;
    auto &g=tree.g;
    int i=g[u].index(s.x),j=g[v].index(s.y);
    moveNeighbor(tree,s.x,u,v);
    moveNeighbor(tree,s.y,v,u);
    swap(g[u].v[i],g[v].v[j]);
    swap(g[u].l[i],g[v].l[j]);
    tree.setlen(u,v,s.center);
}
template<int S,int R>
int exchange(Engine<S,R> &e,double cutoff) {
    vector<Swap> proposals(e.edges.size());
    #pragma omp parallel for schedule(dynamic)
    for(int i=0;i<(int)e.edges.size();i++) {
        auto [u,v]=e.edges[i];
        if(u>=e.n) proposals[i]=alternatives(e,u,v,cutoff);
    }
    stable_sort(proposals.begin(),proposals.end(),[](const Swap &s,const Swap &t){return s.gain>t.gain;});
    vector<bool> touched(e.g.size());
    int count=0;
    for(auto &s:proposals) {
        if(s.gain<1.e-4) break;
        if(touched[s.u] || touched[s.v]) continue;
        applySwap(e.tree,s);
        for(int a:e.g[s.u].v) touched[a]=true;
        for(int a:e.g[s.v].v) touched[a]=true;
        count++;
    }
    if(count>0) {e.order();e.update();}
    return count;
}
