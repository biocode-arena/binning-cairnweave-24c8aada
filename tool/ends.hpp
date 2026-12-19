#pragma once
#include "common.hpp"

namespace ends {
constexpr int K=29, W=13, span=420;
struct Seed {
    uint64_t hash;
    int tip;
    int16_t pos, dir;
    bool operator<(const Seed &b) const {
        return tie(hash,tip,pos)<tie(b.hash,b.tip,b.pos);
    }
};
inline uint64_t mix(uint64_t x) {
    x^=x>>24; x*=0x9e3779b97f4a7c15ULL;
    x^=x>>31; return x;
}
inline int base(string_view s,int tip,int i){
    if(i<0 || i>=int(s.size()))return 4;
    return (tip&1)?3-code[(unsigned char)s[s.size()-1-i]]:code[(unsigned char)s[i]];
}
// Keep the smallest hash in each sliding window over each contig end.
void sketch(string_view s,int tip, vector<Seed> &out){
    uint64_t x=0,y=0;
    Seed q[span+1];
    int valid=0,lo=0,hi=0,prev=-1;
    for(int i=0;i<min(span,int(s.size()));++i) {
        int b=base(s,tip,i);
        if(b<0||b>=4) {valid=0;lo=hi;continue;}
        x=((x<<2)|b)&((1ULL<<(2*K))-1);
        y=(y>>2)|(uint64_t(3-b)<<(2*K-2));
        if(++valid<K)continue;
        Seed z={mix(min(x,y)),tip,int16_t(i+1-K),int16_t(x<y)};
        while(hi>lo && q[hi-1].hash>=z.hash)--hi;
        q[hi++]=z;
        if(q[lo].pos<=z.pos-W)++lo;
        if(q[lo].pos!=prev && (valid>=K+W-1 || valid==K)){
            out.push_back(q[lo]); prev=q[lo].pos;
        }
    }
}
struct Match {
    int a,b;
    int pos,other,dir;
    bool operator<(const Match &r) const{
        return tie(a,b,dir,pos,other)<tie(r.a,r.b,r.dir,r.pos,r.other);
    }
};
double strength(Match m,const vector<Contig> &v) {
    auto &s=v[m.a/2].seq, &t=v[m.b/2].seq;
    int off=m.pos, o2=m.other;
    bool flip=m.dir;
    auto agree=[&](int i) {
        int a=base(s,m.a,off+i);
        int b=base(t,m.b,o2+(flip?K-1-i:i));
        return a>=0 && b>=0 && a<4 && b<4 && (flip?a+b==3:a==b);
    };
    int left=0,right=K;
    while(left>-span && agree(left-1))--left;
    while(right<span && agree(right))++right;
    int length=right-left;
    int x=off+left, y=o2+(flip?K-right:left);
    if(min(x,y)>0 && length<43)return 0;
    if(max(x,y)==0 && flip) return length>=48 ? 1. : .86;
    if(max(x,y)==0) return length>=48 ? .73 : .61;
    double proximity=1.-min(.42,.0012*(x+y));
    if(length>=95)return .69*proximity;
    if(length>=54)return .53*proximity;
    if(length>=35)return .38*proximity;
    return .23*proximity;
}

// Partition minimizers by hash, then group their matches by first
// contig end. Each parallel pass produces deterministically sorted runs.
constexpr int groups=32;
struct Tables {
    array<vector<Seed>,groups> seeds;
    array<vector<Match>,groups> matches;
};
template<class T>
vector<T> gather(vector<Tables> &local,int part,array<vector<T>,groups> Tables::*field) {
    size_t total=0;
    for(auto &row:local)total+=(row.*field)[part].size();
    vector<T> result;
    result.reserve(total);
    for(auto &row:local){
        auto &v=(row.*field)[part];
        result.insert(result.end(),v.begin(),v.end());
        vector<T>().swap(v);
    }
    sort(result.begin(),result.end());
    return result;
}

vector<Link> build(const vector<Contig> &v, vector<unsigned char> &covered) {
    int n=v.size();
    vector<Tables> local(omp_get_max_threads());
    #pragma omp parallel
    {
        vector<Seed> buf;
        auto &table=local[omp_get_thread_num()];
        #pragma omp for schedule(static)
        for(int tip=0;tip<2*n;++tip){
            buf.clear();
            sketch(v[tip/2].seq,tip,buf);
            for(auto s:buf)table.seeds[(s.hash>>20)%groups].push_back(s);
        }
        #pragma omp for schedule(dynamic)
        for(int part=0;part<groups;part++) {
            auto seeds=gather(local,part,&Tables::seeds);
            for(size_t i=0,j;i<seeds.size();i=j){
                for(j=i+1;j<seeds.size() && seeds[i].hash==seeds[j].hash;++j){}
                if(j-i>12)continue;
                for(auto k=i;k<j;k++)for(auto l=k+1;l<j;l++){
                    auto x=seeds[k],y=seeds[l];
                    if(x.tip/2==y.tip/2)continue;
                    int g=static_cast<int>(int64_t(x.tip)*groups/(2*n));
                    table.matches[g].push_back({x.tip,y.tip,x.pos,y.pos,x.dir^y.dir});
                }
            }
        }
    }
    array<vector<Link>,groups> found;
    array<vector<pair<int,int>>,groups> alongBoth;
    #pragma omp parallel for schedule(dynamic)
    for(int part=0;part<groups;part++) {
        auto ms=gather(local,part,&Tables::matches);
        for(size_t i=0,j;i<ms.size();i=j) {
            int a=ms[i].a,b=ms[i].b;
            double val=0,along=0;
            int dir=-1,diag=-1,pos=-1;
            for(j=i;j<ms.size() && ms[j].a==a && ms[j].b==b;++j){
                auto m=ms[j];
                if(val>=1 || j>=i+150 || (along>=.73 && !m.dir))continue;
                // Successive overlapping seeds on the same diagonal
                // are part of the same exact match.
                int d=m.pos+(m.dir? m.other:-m.other);
                bool seen=m.dir==dir && d==diag && m.pos-pos<K;
                dir=m.dir; diag=d; pos=m.pos;
                if(seen)continue;
                double w=strength(m,v);
                val=max(val,w);
                if(!m.dir)along=max(along,w);
            }
            if(along>.60)alongBoth[part].emplace_back(a,b);
            if(val>=.19)found[part].push_back({a,b,val});
        }
    }
    vector<Link> hits;
    vector<pair<int,int>> parallel;
    for(int k=0;k<groups;++k){
        hits.insert(hits.end(),found[k].begin(),found[k].end());
        parallel.insert(parallel.end(),alongBoth[k].begin(),alongBoth[k].end());
    }
    vector<double> degree(2*n);
    for(auto &h:hits){degree[h.a]+=h.support;degree[h.b]+=h.support;}
    // Long parallel matches at *both* ends suggest alternate paths
    // through a bubble. Do not treat those as adjacency evidence.
    for(auto &h:hits){
        if(binary_search(parallel.begin(),parallel.end(),pair<int,int>{h.a^1,h.b^1}) &&
           binary_search(parallel.begin(),parallel.end(),pair<int,int>{h.a,h.b})) h.support=0;
        if(h.support>.7 && degree[h.a]<3.1 && degree[h.b]<3.1) {
            for(int tip:{h.a,h.b}) {
                if(h.support>.85 || v[tip/2].len>=6000)covered[tip]=1;
            }
        }
        h.support/=sqrt(max(1.,(degree[h.a]+degree[h.b])*.25));
        h.a/=2; h.b/=2;
    }
    hits.erase(remove_if(hits.begin(),hits.end(),[](auto e){return e.support==0;}),hits.end());
    return hits;
}
}
