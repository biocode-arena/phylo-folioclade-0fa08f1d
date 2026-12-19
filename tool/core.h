#pragma once
#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <limits>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <unordered_map>
#include <string_view>
#include <utility>
#include <vector>
#include <omp.h>
using namespace std;

struct Range {int begin,end;};

// Noncanonical states have codes above the alphabet. The code equal
// to the alphabet size denotes a completely unobserved character.
inline unsigned allowedStates(int states,int code) {
    if(code<states) return 1u<<code;
    if(code==states) return (1u<<states)-1;
    if(states==4) return code-4;
    if(code==21) return (1u<<2)|(1u<<11); // B = D or N
    if(code==22) return (1u<<3)|(1u<<13); // Z = E or Q
    return (1u<<7)|(1u<<9);               // J = I or L
}
struct Alignment {
    int n=0, len=0, states=4;
    vector<string> seq;
    vector<vector<string>> names;
    vector<Range> loci;
    void partitions(const string &path) {
        ifstream in(path.substr(0,path.find_last_of('/')+1)+"loci.tsv");
        string line;
        int next=0;
        vector<Range> ranges;
        getline(in,line);
        while(getline(in,line)) {
            if(line.empty()) continue;
            istringstream row(line);
            string label;
            int start,end;
            if(!getline(row,label,'\t') || !(row>>start>>end) || start<1 || end<start || end>len) return;
            ranges.push_back({start-1,end});
        }
        sort(ranges.begin(),ranges.end(),[](Range a,Range b){return a.begin<b.begin;});
        vector<Range> pieces;
        for(auto r:ranges) {
            if(r.begin<next) return;
            if(r.begin>next) pieces.push_back({next,r.begin});
            pieces.push_back(r);
            next=r.end;
        }
        if(next<len) pieces.push_back({next,len});
        loci=move(pieces);
    }
    vector<double> freq;
    Alignment(const string &path) {
        ifstream in(path);
        if (!in) throw runtime_error("Cannot read FASTA");
        vector<string> name;
        string line;
        while (getline(in,line)) {
            if (line.empty() || line[0]==';') continue;
            if (line[0]=='>') {
                istringstream row(line.substr(1));
                string label;
                if (!(row>>label)) throw runtime_error("Missing FASTA name");
                name.push_back(label);
                seq.emplace_back();
            } else {
                for (unsigned char c: line) if (!isspace(c) && !seq.empty()) seq.back()+=char(toupper(c));
            }
        }
        n=seq.size();
        if (!n || seq[0].empty()) throw runtime_error("Empty alignment");
        len=seq[0].size();
        long long typical=0, special=0;
        for (auto &s:seq) {
            if ((int)s.size()!=len) throw runtime_error("Unequal sequence lengths");
            for (char c:s) {
                if (strchr("EFILPQZJO",c)) special++;
                if (strchr("ACGTUN",c)) typical++;
            }
        }
        states=(special>0 && special*1000>typical)?20:4;
        string letters=states==4?"ACGT":"ACDEFGHIKLMNPQRSTVWY";
        partitions(path);
        array<char,256> code;
        code.fill(states);
        for(int k=0;k<states;k++) code[(int)letters[k]]=k;
        if(states==4) {
            code['U']=3;
            // Indexed by the four-bit mask in A,C,G,T order.
            string symbols=".ACMGRSVTWYHKDB";
            for(int mask=1;mask<15;mask++) if(mask&(mask-1)) code[(int)symbols[mask]]=4+mask;
        } else {
            code['B']=21; code['Z']=22; code['J']=23;
        }
        freq.assign(states,0.5);
        unordered_map<string_view,int> distinct;
        int keep=0;
        for(int i=0;i<n;i++) {
            for(char &c:seq[i]) c=code[(unsigned char)c];
            auto it=distinct.find(seq[i]);
            if(it!=distinct.end()) names[it->second].push_back(move(name[i]));
            else {
                if(keep!=i) seq[keep]=move(seq[i]);
                distinct.emplace(seq[keep],keep);
                names.push_back({move(name[i])});
                for(char c:seq[keep]) if(c<states) freq[int(c)]++;
                ++keep;
            }
        }
        seq.resize(keep); n=keep;
        double count=accumulate(freq.begin(),freq.end(),0.);
        for(double &f:freq) f/=count;
    }
};
struct Node {
    array<int,3> v{-1,-1,-1};
    array<double,3> l{};
    int degree=0;
    int index(int j) const {
        for(int i=0;i<degree;i++) if(v[i]==j) return i;
        throw runtime_error("Disconnected tree");
    }
    void add(int j,double d) {
        v[degree]=j; l[degree]=d; ++degree;
    }
};
struct Tree {
    int n;
    vector<Node> g;
    explicit Tree(int tips):n(tips),g(max(tips,2*tips-2)){}
    void connect(int a,int b,double l) {
        g[a].add(b,l); g[b].add(a,l);
    }
    double length(int a,int b) const {return g[a].l[g[a].index(b)];}
    void setlen(int a,int b,double l) {
        g[a].l[g[a].index(b)]=g[b].l[g[b].index(a)]=l;
    }
    static string label(const string &s) {
        if(s.find_first_of(" \t\r\n[](),:;_'")==string::npos) return s;
        string t="'";
        for(char c:s) {t+=c; if(c=='\'') t+=c;}
        return t+"'";
    }
    void write(ostream &out, const vector<vector<string>> &names) const {
        auto emit=[&](int k) {
            bool group=names[k].size()>1;
            if(group) out<<"(";
            bool first=true;
            for(auto &id:names[k]) {
                if(!first) out<<",";
                out<<label(id);
                first=false;
            }
            if(group) out<<")";
        };
        if (n<3) {
            if(n==2) {out<<"(";emit(0);out<<",";emit(1);out<<")";}
            else emit(0);
        } else {
            struct Item {int i,p,pos;};
            vector<Item> st{{n,-1,0}};
            while(!st.empty()){
                auto &[i,p,k]=st.back();
                if (i<n) {emit(i);st.pop_back();continue;}
                if(k==0) out<<"(";
                if(k<3 && g[i].v[k]==p) ++k;
                if(k==3) {out<<")";st.pop_back();continue;}
                if(k>0 && (k>1 || g[i].v[0]!=p)) out<<",";
                int j=g[i].v[k++];
                st.push_back({j,i,0});
            }
        }
        out<<";\n";
    }
};
