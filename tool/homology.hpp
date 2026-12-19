#pragma once
#include "common.hpp"

// Very similar profiles can indicate homologous chromosomes instead of
// separate pieces of one chromosome. Check for extensive sequence shared
// across several internal regions, avoiding overlaps at the contig ends.
struct Interior {
    static constexpr int K=21, limit=3072;
    vector<uint64_t> words;
    static uint32_t key(uint64_t word) {return word>>32;}

    void init(string_view seq,uint32_t block) {
        if(seq.size()<8000)return;
        words.reserve(min<size_t>(seq.size()/100,limit*2));
        uint64_t x=0,y=0;
        int run=0;
        for(int i=1000;i<int(seq.size())-1000;++i){
            int c=code[(unsigned char)seq[i]];
            if(c==4){run=0;continue;}
            x=((x<<2)|c)&((1ULL<<(K*2))-1);
            y=(y>>2)|(uint64_t(3-c)<<(2*K-2));
            if(++run<K)continue;
            uint64_t h=min(x,y);
            h=(h^(h>>21))*0x9e3779b97f4a7c15ULL;
            if(h>>57)continue;
            words.push_back(((h>>25)<<32) | (block+uint32_t(i/8192)));
        }
        sort(words.begin(),words.end());
        words.erase(unique(words.begin(),words.end(),[](uint64_t x,uint64_t y){
            return key(x)==key(y);
        }),words.end());
        if(words.size()>limit) words.resize(limit);
    }
    void join(Interior &o) {
        if(o.words.empty())return;
        if(words.empty()) {words.swap(o.words);return;}
        vector<uint64_t> next;
        next.reserve(min<size_t>(limit,words.size()+o.words.size()));
        size_t l=0,r=0;
        while(next.size()<limit && (l<words.size() || r<o.words.size())){
            uint64_t val=r==o.words.size() || (l<words.size() && words[l]<o.words[r]) ?
                words[l++] : o.words[r++];
            if(next.empty() || key(val)!=key(next.back()))next.push_back(val);
        }
        words.swap(next);
        vector<uint64_t>().swap(o.words);
    }
    bool redundant(const Interior &o,double shorter) const {
        if(min(words.size(),o.words.size())<160)return false;
        size_t i=0,j=0;
        vector<uint32_t> a,b;
        while(i<words.size() && j<o.words.size()){
            uint32_t x=key(words[i]),y=key(o.words[j]);
            if(x<y)++i;
            else if(y<x)++j;
            else{
                a.push_back(uint32_t(words[i++]));
                b.push_back(uint32_t(o.words[j++]));
            }
        }
        if(a.size()<max(10.,.035*min(i,j)))return false;
        auto loci=[](vector<uint32_t>& x) {
            sort(x.begin(),x.end());
            return int(unique(x.begin(),x.end())-x.begin());
        };
        return min(loci(a),loci(b))>=clamp(shorter/41000.,4.,35.);
    }
};
