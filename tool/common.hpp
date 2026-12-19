#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <stdexcept>
#include <string>
#include <string_view>
#include <deque>
#include <fcntl.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>
#include <omp.h>
using namespace std;

inline double sq(double x) { return x*x; }
inline double unit(double x) {return clamp(x,0.,1.);}

struct Contig {
    string id;
    string_view seq;
    vector<double> depth, var;
    int len=0;
};

// Single-line records can be viewed in-place. Store only the joined
// sequence for wrapped records. Both storages outlive the contig views.
struct Assembly {
    const char *data;
    size_t length;
    deque<string> joined;
    Assembly(const char *path){
        int fd=open(path,O_RDONLY);
        if(fd<0) throw runtime_error("Cannot open FASTA");
        struct stat st{};
        if(fstat(fd,&st) || st.st_size<=0) {
            close(fd); throw runtime_error("Cannot size FASTA");
        }
        length=st.st_size;
        data=(const char*)mmap(nullptr,length,PROT_READ,MAP_PRIVATE,fd,0);
        close(fd);
        if(data==MAP_FAILED) throw runtime_error("Cannot map FASTA");
    }
    ~Assembly(){munmap((void*)data,length);}
    Assembly(const Assembly&)=delete;
    string_view sequence(string_view raw) {
        while(!raw.empty() && raw.back()<=' ') raw.remove_suffix(1);
        while(!raw.empty() && raw.front()<=' ') raw.remove_prefix(1);
        size_t e=raw.find('\n');
        if(e==string_view::npos)return raw;
        auto &s=joined.emplace_back();
        s.reserve(raw.size());
        for(;;){
            auto line=raw.substr(0,e);
            while(!line.empty() && line.back()<=' ') line.remove_suffix(1);
            while(!line.empty() && line.front()<=' ') line.remove_prefix(1);
            s.append(line);
            if(e==string_view::npos) break;
            raw.remove_prefix(e+1); e=raw.find('\n');
        }
        return s;
    }
};

// Use the table by name even if its order differs from the assembly.
vector<Contig> readInput(Assembly &f, const char *table) {
    vector<Contig> v;
    string line;
    string_view raw(f.data,f.length);
    size_t start=raw.find('>');
    while(start!=string_view::npos){
        size_t e=raw.find('\n',start);
        if(e==string_view::npos)throw runtime_error("Missing FASTA sequence");
        string_view id=raw.substr(start+1,e-start-1);
        id.remove_prefix(min(id.size(),id.find_first_not_of(" \t")));
        id=id.substr(0,id.find_first_of(" \t\r"));
        start=raw.find('>',e+1);
        v.emplace_back();
        v.back().id=id;
        v.back().seq=f.sequence(raw.substr(e+1,start-e-1));
        if(v.back().id.empty() || v.back().seq.empty())
            throw runtime_error("Empty FASTA name or sequence");
    }
    if(v.empty()) throw runtime_error("Empty FASTA");
    ifstream d(table);
    if(!getline(d,line)) throw runtime_error("Cannot read depth table");
    int m=(count(line.begin(),line.end(),'\t')-2)/2;
    if(m<=0) throw runtime_error("No samples in depth table");
    unordered_map<string,int> names;
    for(int i=0; i<int(v.size()); ++i) {
        v[i].len=v[i].seq.size();
        names[v[i].id]=i;
        v[i].depth.resize(m); v[i].var.resize(m);
    }
    while(getline(d,line)){
        size_t p=line.find('\t');
        auto it=names.find(line.substr(0,p));
        if(it==names.end() || p==string::npos) continue;
        auto &c=v[it->second];
        for(int j=0;j<2;++j) if(p!=string::npos) p=line.find('\t',p+1);
        if(p==string::npos) continue;
        char *tail=line.data()+p;
        for(int j=0;j<m;++j) {
            double x=strtod(tail,&tail),y=strtod(tail,&tail);
            c.depth[j]=isfinite(x) ? max(0.,x) : 0.;
            c.var[j]=isfinite(y) ? max(0.,y) : 0.;
        }
    }
    return v;
}

struct Link {
    int a, b;
    double support;
};

inline const array<uint8_t,256> code=[](){
    array<uint8_t,256> c; c.fill(4);
    for(int i=0;i<4;i++) c["ACGT"[i]]=c["acgt"[i]]=i;
    return c;
}();
