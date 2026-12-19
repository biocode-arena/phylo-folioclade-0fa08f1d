#pragma once
#include "nni.h"

struct Regraft {
    double gain=0;
    int a=-1,u=-1,b=-1,c=-1,x=-1,y=-1;
    array<double,3> len;
    vector<int> neighborhood;
};

template<int S,int R> struct Placement {
    Engine<S,R> &e;
    Scratch &w;
    const vector<double> &loss;
    double base;
    int depth;
    double tolerance;
    int a,u,b,c;
    Regraft best;
    vector<int> path;
    V *pruned;

    Placement(Engine<S,R> &engine,const vector<double> &cost,double current,int radius,double limit):
        e(engine),w(engine.workspace()),loss(cost),base(current),depth(radius),tolerance(limit) {}

    // Correct for scaling accumulated below a node, excluding the
    // edge from the node to its parent.
    double offset(int x,int parent) const {
        if(x<e.n) return 0;
        auto [p,q]=e.other(x,parent);
        return e.offsets[e.slot(p,x)]+e.offsets[e.slot(q,x)];
    }
    // Optimize the three edges incident to the hypothesized attachment.
    double attach(int x,int y,const V *f,const V *g,double correction,double from) {
        V *temp=w.at(2),*z=w.at(3),*xt=w.at(4),*yt=w.at(5);
        V *at=w.at(6),*xr=w.at(7),*yr=w.at(8);
        e.product(f,g,xr);
        e.raw(y,x,yr);
        double split=e.tree.length(x,y)*.5;
        e.push(xr,split,xt);
        e.push(yr,split,yt);
        e.product(xt,yt,temp);
        e.spectral(pruned,temp,z);
        auto res=e.optimize(z,from+split,4);
        double gain=res.score-correction-base;
        if(gain < -tolerance) return gain;
        array<double,3> len{res.t,split,split};
        for(int cycle=0;cycle<2;cycle++) {
            e.push(pruned,len[0],at);
            e.product(at,yt,temp);
            e.spectral(xr,temp,z);
            len[1]=e.optimize(z,len[1],4,false).t;
            e.push(xr,len[1],xt);
            e.product(at,xt,temp);
            e.spectral(yr,temp,z);
            len[2]=e.optimize(z,len[2],4,false).t;
            e.push(yr,len[2],yt);
            e.product(xt,yt,temp);
            e.spectral(pruned,temp,z);
            res=e.optimize(z,len[0],4);
            len[0]=res.t;
            gain=res.score-correction-base;
            if(gain>best.gain) {
                best={gain,a,u,b,c,x,y,len,path};
                best.neighborhood.push_back(y);
            }
            if(gain<-.5) break;
        }
        return gain;
    }
    // Only the message entering each visited node from the prune
    // point needs to be recomputed as the search walks away from it.
    void walk(int prev,int x,const V *enter,double scale,int step,double from) {
        path.push_back(x);
        auto [l,r]=e.other(x,prev);
        for(int y:{l,r}) {
            int other=y==l?r:l;
            const V *side=e.in(other,x);
            double offsetX=scale+e.offsets[e.slot(other,x)];
            double gain=0;
            if(step>1) gain=attach(x,y,enter,side,offsetX+offset(y,x),from);
            if(step==depth || y<e.n || gain < -tolerance*2) continue;
            if(loss[e.slot(y,x)]>tolerance*3) continue;
            V *next=w.at(10+step);
            double len=e.tree.length(x,y);
            double delta=e.combine(enter,side,len,next);
            walk(x,y,next,offsetX+delta,step+1,from+len);
        }
        path.pop_back();
    }
    Regraft search(int node,int subtree) {
        u=node;a=subtree;
        auto [left,right]=e.other(u,a);
        if((left<e.n || loss[e.slot(left,u)]>tolerance) &&
           (right<e.n || loss[e.slot(right,u)]>tolerance)) return best;
        pruned=w.at(0);
        e.raw(a,u,pruned);
        for(int toward:{left,right}) {
            c=toward; b=c==left?right:left;
            if(c<e.n || loss[e.slot(c,u)]>tolerance) continue;
            V *back=w.at(1), *enter=w.at(9);
            e.raw(b,u,back);
            double tc=e.tree.length(u,c);
            e.push(back,min(maxLen,e.tree.length(u,b)+tc),enter);
            path={a,u,b};
            walk(u,c,enter,offset(a,u)+offset(b,u),1,e.tree.length(a,u)+tc);
        }
        return best;
    }
};

template<int S,int R>
int regraft(Engine<S,R> &e,int depth,double tolerance) {
    vector<double> loss(e.msg.size());
    #pragma omp parallel for schedule(dynamic)
    for(int i=0;i<(int)e.edges.size();i++) {
        auto [u,v]=e.edges[i];
        if(u<e.n) continue;
        Scratch &w=e.workspace();
        V *f=w.at(0),*g=w.at(1),*z=w.at(2);
        e.raw(u,v,f);e.raw(v,u,g);
        e.spectral(f,g,z);
        double d=e.scoreAt(z,e.tree.length(u,v))-e.scoreAt(z,minLen);
        loss[e.slot(u,v)]=loss[e.slot(v,u)]=d;
    }
    // A long series of weak edges can make the local placement
    // search branch at nearly every step. Bound the radius by work.
    long long weak=0;
    for(auto [a,b]:e.edges) if(a>=e.n && loss[e.slot(a,b)]<=tolerance) ++weak;
    if(!weak) return 0;
    long long work=weak*e.pat.m*S*S;
    if(work>8000000) depth=min(depth,3);
    if(work>80000000) depth=min(depth,2);
    double total=accumulate(e.pat.weight.begin(),e.pat.weight.end(),0.);
    double base=e.logL()+total*log(R);
    vector<Regraft> moves(3*(e.n-2));
    #pragma omp parallel for schedule(dynamic)
    for(int i=0;i<(int)moves.size();i++) {
        int u=e.n+i/3;
        Placement<S,R> job(e,loss,base,depth,tolerance);
        moves[i]=job.search(u,e.g[u].v[i%3]);
    }
    stable_sort(moves.begin(),moves.end(),[](auto &a,auto &b){return a.gain>b.gain;});
    vector<bool> marked(e.g.size());
    int count=0;
    for(auto &m:moves) {
        if(m.gain<.03) break;
        bool ok=true;
        for(int k:m.neighborhood) if(marked[k]) ok=false;
        if(!ok) continue;
        for(int k:m.neighborhood) marked[k]=true;
        double bridge=min(maxLen,e.tree.length(m.u,m.b)+e.tree.length(m.u,m.c));
        moveNeighbor(e.tree,m.b,m.u,m.c);
        moveNeighbor(e.tree,m.c,m.u,m.b);
        e.tree.setlen(m.b,m.c,bridge);
        moveNeighbor(e.tree,m.x,m.y,m.u);
        moveNeighbor(e.tree,m.y,m.x,m.u);
        e.g[m.u].v={m.a,m.x,m.y};
        for(int i=0;i<3;i++) e.tree.setlen(m.u,e.g[m.u].v[i],m.len[i]);
        count++;
    }
    if(count) {e.order();e.update();}
    return count;
}
