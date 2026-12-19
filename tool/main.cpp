#include "join.h"
#include "spr.h"
#include "estimate.h"

template<int S>
Model<S,4> fitTree(const Alignment &a,Tree &tree,const Columns &columns,int cap,bool preliminary) {
    Patterns p(a,columns,cap);
    Engine<S,4> engine(tree,p,a);
    engine.update();
    Relaxation<S> history;
    // Simultaneous length updates and disjoint topology proposals
    // need not improve the global likelihood together.
    Tree best=tree;
    auto model=engine.model;
    double high=engine.logL();
    bool current=true;
    auto remember=[&]() {
        double score=engine.logL();
        current=score>=high;
        if(current) {high=score;best=tree;model=engine.model;}
    };
    double delta=1,shapeChange=1;
    bool changed=true;
    int rounds=preliminary?5:8;
    for(int i=0;i<rounds+8;i++) {
        bool fitShape=i<rounds && i%2==0;
        if(i<rounds && (delta>.002 || i<3)) delta=estimate(engine,history,fitShape);
        else engine.smooth();
        if(fitShape) {
            double span=max(.95/pow(1.+i,.9),min(.95,shapeChange));
            shapeChange=engine.shape(span);
        }
        int moves=0;
        if(changed || i>=rounds-1 || i==3)
            moves=exchange(engine,10.);
        changed=moves>0;
        remember();
        if(!changed && (i>=rounds-1 || (i>=3 && delta<.001 && shapeChange<.01))) break;
    }
    if(!preliminary) {
        if(!current) {
            tree=best;
            engine.model=model;
            engine.order();engine.update();
        }
        for(int k=0;k<3;k++) {
            if(!regraft(engine,5,6.)) break;
            for(int j=0;j<4;j++) {
                engine.smooth();
                int count=exchange(engine,10.);
                remember();
                if(j>0 && !count) break;
            }
        }
    }
    tree=move(best);
    return model;
}

template<int S>
void refine(const Alignment &a,Tree &tree) {
    if(a.n<4) return;
    Columns columns(a);
    if(columns.rep.empty()) return;
    // Budget four rate categories at each directed edge plus private
    // work buffers. Round down to whole SIMD blocks.
    long long bytes=8LL*S*4*(4LL*a.n+16LL*omp_get_max_threads());
    int large=int((4LL<<30)/bytes)/4*4;
    if(large<32) return;
    int small=min(large,max(512,large/6));
    if((int)columns.rep.size()<=small*2 || large==small) {
        fitTree<S>(a,tree,columns,large,false);
        return;
    }
    auto model=fitTree<S>(a,tree,columns,small,true);
    Patterns p(a,columns,large);
    Engine<S,4> engine(tree,p,a);
    engine.model=model;
    engine.update();
    Relaxation<S> history;
    Tree best=tree;
    double high=engine.logL();
    estimate(engine,history,false);
    for(int i=0;i<7;i++) {
        int count=exchange(engine,8.);
        double score=engine.logL();
        if(score>high) {high=score;best=tree;}
        if(!count && i>0) break;
        engine.smooth();
    }
    // A weak split can be several interchanges from the correct
    // attachment after refining on a smaller pattern sample.
    if(regraft(engine,4,5.)) {
        for(int j=0;j<3;j++) {
            engine.smooth();
            int count=exchange(engine,8.);
            double score=engine.logL();
            if(score>high) {high=score;best=tree;}
            if(!count && j>0) break;
        }
    }
    tree=move(best);
}

int main(int argc,char **argv) {
    try {
        if(argc!=4) throw runtime_error("usage: run.sh msa.fasta out.nwk threads");
        omp_set_dynamic(0);
        Alignment a(argv[1]);
        omp_set_num_threads(clamp(atoi(argv[3]),1,max(1,a.n)));
        Tree t=joinTree(a);
        if(a.states==4) refine<4>(a,t);
        else refine<20>(a,t);
        ofstream out(argv[2]);
        t.write(out,a.names);
        out.close();
        if(!out) throw runtime_error("Cannot write output");
    } catch(const exception &e) {cerr<<"FolioClade: "<<e.what()<<'\n';return 1;}
}
