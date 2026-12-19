#pragma once
#include "core.h"

// Pack 64 residues into two (DNA) or five (amino acid) bit planes,
// with a separate observation mask. A mismatch is an OR of XORs.
template<int B> struct Metric {
    struct Block {
        uint64_t valid=0;
        uint64_t bits[B]{};
    };
    struct Part {int lo,hi;double scale;};
    vector<Part> part;
    vector<vector<Block>> rows;
    double sat,alpha;
    Metric(const Alignment &a):rows(a.n) {
        sat=max(.1,1.-inner_product(a.freq.begin(),a.freq.end(),a.freq.begin(),0.));
        alpha=a.states==4?.8:1.;
        auto loci=a.loci;
        if(loci.size()<=1 || loci.size()*32>(unsigned)a.len) loci={{0,a.len}};
        int words=0;
        for(auto r:loci) {
            int next=words+(r.end-r.begin+63)/64;
            part.push_back({words,next,1.});words=next;
        }
        #pragma omp parallel for
        for(int i=0;i<a.n;i++) {
            rows[i].resize(words);
            for(int j=0;j<(int)loci.size();j++) {
                int start=loci[j].begin,end=loci[j].end;
                for(int k=start;k<end;k++) {
                    int state=a.seq[i][k];
                    if(state>=a.states) continue;
                    auto &block=rows[i][part[j].lo+(k-start)/64];
                    uint64_t bit=1ULL<<((k-start)&63);
                    block.valid|=bit;
                    for(int q=0;q<B;q++) if(state&(1<<q)) block.bits[q]|=bit;
                }
            }
        }
        // With incomplete locus coverage, account for the fact that
        // some pairs overlap only in particularly fast or slow loci.
        if(part.size()>1) {
            vector<double> diff(part.size()),total(part.size());
            #pragma omp parallel for schedule(dynamic)
            for(int j=0;j<(int)loci.size();j++) {
                double x=0,y=0;
                for(int k=loci[j].begin;k<loci[j].end;k++) {
                    int counts[20]{},obs=0;
                    for(auto &s:a.seq) if(s[k]<a.states) {counts[(int)s[k]]++;obs++;}
                    if(obs<2) continue;
                    double d=0;
                    for(int c=0;c<a.states;c++) d+=double(counts[c])*(obs-counts[c]);
                    x+=d/(double(obs)*(obs-1)); y++;
                }
                diff[j]=x; total[j]=y;
            }
            double mean=accumulate(diff.begin(),diff.end(),0.)/max(1.,accumulate(total.begin(),total.end(),0.));
            if(mean>1e-9)
                for(int j=0;j<(int)part.size();j++) part[j].scale=clamp((diff[j]/mean+10)/(total[j]+10),.1,8.);
        }
    }
    double operator()(int i,int j) const {
        double shared=0,changed=0;
        auto a=rows[i].data(),b=rows[j].data();
        for(auto &p:part) {
            int overlap=0,diff=0;
            for(int k=p.lo;k<p.hi;k++) {
                uint64_t mask=a[k].valid&b[k].valid;
                uint64_t neq=0;
                for(int q=0;q<B;q++) neq|=a[k].bits[q]^b[k].bits[q];
                overlap+=__builtin_popcountll(mask);
                diff+=__builtin_popcountll(mask&neq);
            }
            shared+=overlap*p.scale;
            changed+=diff;
        }
        if(shared==0) return -1;
        double z=max(0.04,1-changed/(shared*sat));
        return min(8.,alpha*sat*(pow(z,-1/alpha)-1));
    }
};
using Matrix=vector<vector<double>>;

inline void fillGaps(Matrix &d,Matrix &v) {
    int n=d.size();
    double mean=0; long long count=0;
    bool missing=false;
    for(auto &r:d) for(double l:r) {
        missing|=l<0;
        if(l>0) {mean+=l;count++;}
    }
    mean/=max(count,1LL);
    v=d;
    if(!missing) return;
    // Impute using short two-edge paths through shared observations.
    // Read only the original pair distances during this pass.
    vector<vector<int>> near(n);
    for(int i=0;i<n;i++) {
        auto &list=near[i];
        for(int k=0;k<n;k++) if(k!=i && d[i][k]>=0) list.push_back(k);
        int take=min(32,(int)list.size());
        partial_sort(list.begin(),list.begin()+take,list.end(),[&](int j,int k) {
            return d[i][j]==d[i][k]?j<k:d[i][j]<d[i][k];
        });
        list.resize(take);
    }
    #pragma omp parallel for schedule(dynamic)
    for(int i=0;i<n;i++) for(int j=0;j<i;j++) if(d[i][j]<0) {
        double best=2*mean;
        for(int k:near[i]) if(d[j][k]>=0) best=min(best,d[i][k]+d[j][k]);
        for(int k:near[j]) if(d[i][k]>=0) best=min(best,d[j][k]+d[i][k]);
        v[i][j]=v[j][i]=min(best,mean*1.15);
    }
    for(int i=0;i<n;i++) for(int j=0;j<n;j++) if(d[i][j]<0) {
        d[i][j]=v[i][j]; v[i][j]+=mean;
    }
}

template<int B>
Tree joinGroup(const vector<int> &tips,const Metric<B> &dist) {
    int n=tips.size();
    Tree t(n);
    if(n<3) return t;
    Matrix d(n,vector<double>(n)),v;
    vector<double> sum(n),tot(n);
    vector<int> id(n);
    iota(id.begin(),id.end(),0);
    #pragma omp parallel for schedule(dynamic)
    for(int i=0;i<n;i++) for(int j=0;j<i;j++) d[i][j]=d[j][i]=dist(tips[i],tips[j]);
    fillGaps(d,v);
    for(int i=0;i<n;i++) for(int j=0;j<n;j++) {
        sum[i]+=d[i][j];tot[i]+=v[i][j];
    }
    auto clip=[](double x){return clamp(x,1e-6,6.);};
    vector<int> position(2*n-2);
    iota(position.begin(),position.end(),0);
    vector<pair<int,int>> pairs;
    for(int m=n;m>3;m--) {
        if(pairs.empty() && m>600) {
            // Batch disjoint row minima while the matrix is large.
            vector<tuple<double,int,int>> best(m);
            #pragma omp parallel for
            for(int b=0;b<m;b++) {
                double low=numeric_limits<double>::infinity();
                int mate=-1;
                for(int c=0;c<m;c++) if(c!=b) {
                    double q=(m-2)*d[b][c]-sum[b]-sum[c];
                    if(q<low) {low=q;mate=c;}
                }
                best[b]={low,b,mate};
            }
            sort(best.begin(),best.end());
            vector<bool> used(m);
            for(auto [q,b,c]:best) if(!used[b] && !used[c]) {
                pairs.emplace_back(id[b],id[c]);
                used[b]=used[c]=true;
                if((int)pairs.size()>=m/8) break;
            }
            // Highly similar rows can all prefer the same partner.
            // Fill a small minimum batch using still available tips.
            for(int b=0;b<m && (int)pairs.size()<m/64;b++) if(!used[b]) {
                double low=numeric_limits<double>::infinity();
                int mate=-1;
                for(int c=0;c<m;c++) if(c!=b && !used[c]) {
                    double q=(m-2)*d[b][c]-sum[b]-sum[c];
                    if(q<low) {low=q;mate=c;}
                }
                if(mate>=0) {
                    pairs.emplace_back(id[b],id[mate]);
                    used[b]=used[mate]=true;
                }
            }
            reverse(pairs.begin(),pairs.end());
        }
        int i=0,j=1;
        if(pairs.empty()) {
            double best=numeric_limits<double>::infinity();
            for(int b=1;b<m;b++) for(int c=0;c<b;c++) {
                double q=(m-2)*d[b][c]-sum[b]-sum[c];
                if(q<best) {best=q;i=c;j=b;}
            }
        } else {
            i=position[pairs.back().first]; j=position[pairs.back().second];
            pairs.pop_back(); if(i>j) swap(i,j);
        }
        int u=2*n-m;
        double li=(d[i][j]+(sum[i]-sum[j])/(m-2))*.5,lj=d[i][j]-li;
        t.connect(u,id[i],clip(li)); t.connect(u,id[j],clip(lj));
        double w=0.5;
        if(v[i][j]>1e-10) w=clamp(.5+.5*(tot[j]-tot[i])/((m-2)*v[i][j]),0.,1.);
        sum[i]=tot[i]=0;
        for(int k=0;k<m;k++) if(k!=i && k!=j) {
            double dl=w*(d[i][k]-li)+(1-w)*(d[j][k]-lj);
            double vl=w*v[i][k]+(1-w)*v[j][k]-w*(1-w)*v[i][j];
            sum[i]+=dl; sum[k]+=dl-d[i][k]-d[j][k];
            tot[i]+=vl; tot[k]+=vl-v[i][k]-v[j][k];
            d[k][i]=d[i][k]=dl;v[k][i]=v[i][k]=vl;
        }
        id[i]=u; position[u]=i;
        if(j!=m-1) {
            swap(d[j],d[m-1]);swap(v[j],v[m-1]);
            for(int k=0;k<m;k++) {swap(d[k][j],d[k][m-1]);swap(v[k][j],v[k][m-1]);}
            sum[j]=sum[m-1];tot[j]=tot[m-1];id[j]=id[m-1];position[id[j]]=j;
        }
    }
    for(int i=0;i<3;i++){
        int j=(i+1)%3,k=(i+2)%3;
        t.connect(2*n-3,id[i],clip(.5*(d[i][j]+d[i][k]-d[j][k])));
    }
    return t;
}

// Split very large problems along a long path in the distance
// geometry. Each child retains one opposite tip to locate the bridge.
template<int B>
Tree divideJoin(const vector<int> &tips,const Metric<B> &dist,int limit) {
    int n=tips.size();
    if(n<=limit) return joinGroup(tips,dist);
    auto far=[&](int k) {
        int end=(k+1)%n;
        double best=-1;
        for(int j=0;j<n;j++) if(j!=k) {
            double d=dist(tips[k],tips[j]);
            if(d>best) {best=d;end=j;}
        }
        return end;
    };
    int left=far(n/2),right=far(left);
    vector<pair<double,int>> pos(n);
    #pragma omp parallel for
    for(int j=0;j<n;j++) {
        double d=dist(tips[left],tips[j])-dist(tips[right],tips[j]);
        pos[j]={j==left?-20.:j==right?20.:d,j};
    }
    sort(pos.begin(),pos.end());
    int cut=n/2;
    double gap=0;
    for(int j=n/4;j<3*n/4;j++) {
        double delta=pos[j].first-pos[j-1].first;
        if(delta>gap) {gap=delta;cut=j;}
    }
    Tree out(n);
    int next=n;
    int joint[2];
    double len[2];
    for(int h=0;h<2;h++) {
        vector<int> sub,map;
        for(int i=h?cut:0;i<(h?n:cut);i++) {
            map.push_back(pos[i].second);
            sub.push_back(tips[map.back()]);
        }
        sub.push_back(tips[h?left:right]);
        map.push_back(-1);
        Tree piece=divideJoin(sub,dist,limit);
        for(int i=piece.n;i<(int)piece.g.size();i++) map.push_back(next++);
        int anchor=piece.n-1;
        joint[h]=map[piece.g[anchor].v[0]];
        len[h]=piece.g[anchor].l[0];
        for(int i=0;i<(int)map.size();i++) if(i!=anchor) {
            for(int k=0;k<piece.g[i].degree;k++) {
                int j=piece.g[i].v[k];
                if(j>i && j!=anchor) out.connect(map[i],map[j],piece.g[i].l[k]);
            }
        }
    }
    double link=dist(tips[left],tips[right]);
    out.connect(joint[0],joint[1],clamp(len[0]+len[1]-link,1e-6,1.));
    return out;
}

Tree joinTree(const Alignment &a) {
    vector<int> ids(a.n);
    iota(ids.begin(),ids.end(),0);
    int limit=4096;
    if(a.states==4) return divideJoin(ids,Metric<2>(a),limit);
    return divideJoin(ids,Metric<5>(a),limit);
}
