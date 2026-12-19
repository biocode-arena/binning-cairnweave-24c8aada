#pragma once
#include "common.hpp"

// zlib is used for gzip I/O only. The runtime in the toolchain
// supplies this API even when the development headers are absent.
extern "C" {
    struct gzFile_s;
    gzFile_s *gzdopen(int, const char*);
    int gzread(gzFile_s*, void*, unsigned int);
    int gzclose(gzFile_s*);
}
namespace alignments {
using Byte=unsigned char;
uint32_t u32(const Byte *b) {
    return b[0]+(b[1]<<8)+(b[2]<<16)+(uint32_t(b[3])<<24);
}
struct Reader {
    gzFile_s *f=nullptr;
    Reader(const string &path,uint64_t offset=0) {
        int fd=open(path.c_str(),O_RDONLY);
        if(fd<0)return;
        if(lseek(fd,offset>>16,SEEK_SET)>=0)f=gzdopen(fd,"rb");
        if(!f)close(fd);
        else if(!skip(offset&65535)) {gzclose(f);f=nullptr;}
    }
    ~Reader(){if(f) gzclose(f);}
    bool read(void *p,int len){return f && gzread(f,p,len)==len;}
    bool skip(int n) {
        Byte tmp[16384];
        while(n>0) {
            int s=min(n,int(sizeof(tmp)));
            if(!read(tmp,s))return false;
            n-=s;
        }
        return true;
    }
    int number() {
        Byte b[4];
        return read(b,4)?int(u32(b)):-1;
    }
};
struct Range { uint64_t first=0,last=0; };
struct Sample {
    string path;
    vector<int> ref;
    vector<Range> regions;
    int readLength=0;
    bool paired=false;

    // Read the BAM reference dictionary, then sample alignment lengths.
    bool header(const unordered_map<string,int> &names) {
        Reader f(path);
        if(f.number()!=0x014d4142)return false;
        int l=f.number();
        if(l<0||l>(1<<28)||!f.skip(l))return false;
        int n=f.number();
        if(n<1||n>20000000)return false;
        for(int i=0;i<n;++i){
            int k=f.number();
            if(k<=0||k>(1<<20))return false;
            string id(k,'\0');
            if(!f.read(id.data(),k) || f.number()<0)return false;
            id.pop_back();
            auto it=names.find(id);
            ref.push_back(it==names.end()?-1:it->second);
        }
        vector<int> lens;
        for(int j=0;j<100;++j) {
            int n=f.number();
            Byte b[32];
            if(n<32||!f.read(b,32))break;
            if(!(b[15]&9)) {
                lens.push_back(u32(b+16));
                paired|=b[14]&1;
            }
            if(!f.skip(n-32))break;
        }
        if(lens.empty())return false;
        sort(lens.begin(),lens.end());
        readLength=lens[lens.size()/2];
        return true;
    }

    bool shortPairs() const { return paired && readLength<1200; }
    int flank() const {
        return shortPairs()?max(950,6*readLength):max(6000,2*readLength);
    }

    // BAI virtual offsets for the prefix and the start of the suffix.
    bool index(const vector<Contig> &v) {
        ifstream in(path+".bai",ios::binary);
        if(!in && path.size()>4)in.open(path.substr(0,path.size()-4)+".bai",ios::binary);
        auto get32=[&]() {
            Byte v[4]={};
            in.read((char*)v,4); return int(u32(v));
        };
        if(!in || get32()!=0x01494142 || get32()!=int(ref.size()))return false;
        vector<Range> result;
        for(size_t i=0;i<ref.size();i++){
            int n=get32();
            if(n<0||n>40000)return false;
            for(int j=0;j<n;++j){
                get32();
                int chunks=get32();
                if(chunks<0 || chunks>(1<<26))return false;
                in.ignore(16LL*chunks);
            }
            n=get32();
            if(n<0||n>40000)return false;
            Range r;
            int margin=flank();
            int target=ref[i]<0 ? n : max(0,(v[ref[i]].len-margin)/16384);
            for(int j=0;j<n;j++){
                uint64_t pos=unsigned(get32());
                pos|=uint64_t(unsigned(get32()))<<32;
                if(!r.first)r.first=pos;
                if(pos && (j<=target || !r.last))r.last=pos;
            }
            if(!in)return false;
            result.push_back(r);
        }
        regions.swap(result);
        return true;
    }
};

struct Support {
    int id;
    float strength;
};
// Find the SA:Z auxiliary field, skipping the other typed tags.
const Byte *supplementary(const Byte *p,const Byte *end) {
    auto width=[](int type) {
        switch(type) {
            case 'A': case 'c': case 'C': return 1;
            case 's': case 'S': return 2;
            case 'i': case 'I': case 'f': return 4;
            case 'd': return 8;
        }
        return 0;
    };
    while(end-p>=3) {
        if(!memcmp(p,"SAZ",3))return p+3;
        int type=p[2]; p+=3;
        if(type=='Z'||type=='H') {
            auto zero=(const Byte*)memchr(p,0,end-p);
            if(!zero)break;
            p=zero+1;
        } else {
            uint64_t len=width(type);
            if(type=='B') {
                if(end-p<5 || !width(*p))break;
                len=5+uint64_t(width(*p))*u32(p+1);
            } else if(!len)break;
            if(len>size_t(end-p))break;
            p+=len;
        }
    }
    return nullptr;
}

// Read the reference and mapping quality of supplementary alignments.
void splitLinks(const vector<Byte> &rec,const unordered_map<string,int> &names,int id,
                vector<Support> &out) {
    auto p=rec.data();
    size_t len=u32(p+16);
    size_t start=32+p[8]+4*(p[12]+256*p[13])+len+(len+1)/2;
    if(start>=rec.size())return;
    auto end=p+rec.size();
    auto tag=supplementary(p+start,end);
    if(!tag)return;
    auto e=(const Byte*)memchr(tag,0,end-tag);
    if(!e)return;
    string s((const char*)tag,e-tag);
    size_t i=0;
    while(i<s.size()) {
        size_t j=s.find(';',i),k=s.find(',',i);
        if(k>=j || j==string::npos)break;
        auto it=names.find(s.substr(i,k-i));
        if(it!=names.end() && it->second!=id) {
            for(int f=0;f<3 && k<j;f++)k=s.find(',',k+1);
            if(k<j && atoi(s.c_str()+k+1)>=20)out.push_back({it->second,1.f});
        }
        i=j+1;
    }
}

struct Mate {
    int dest,there,here;
    float weight;
};
void tally(vector<Mate> &pairs,int margin,vector<Support> &out){
    // Distinct alignment coordinates, and a coherent interval on the
    // mate contig. Use only the strongest interval per destination.
    sort(pairs.begin(),pairs.end(),[](Mate a,Mate b){
        return tie(a.dest,a.there,a.here,a.weight)<tie(b.dest,b.there,b.here,b.weight);
    });
    for(size_t i=0,j;i<pairs.size();i=j) {
        size_t first=i;
        double count=0,best=0;
        for(j=i;j<pairs.size() && pairs[j].dest==pairs[i].dest;++j) {
            if(j+1<pairs.size() && pairs[j].dest==pairs[j+1].dest &&
               pairs[j].there==pairs[j+1].there && pairs[j].here==pairs[j+1].here)
                pairs[j].weight=0;
            count+=pairs[j].weight;
            while(pairs[j].there-pairs[first].there>margin)
                count-=pairs[first++].weight;
            best=max(best,count);
        }
        if(best>0)out.push_back({pairs[i].dest,float(best)});
    }
}

// The BAMs are coordinate sorted. From each chosen window, decode only
// up to the end of the relevant interval. Count primary observations.
void observe(const Sample &s,int ref,const vector<Contig> &v,
             const unordered_map<string,int> &names,const vector<unsigned char> &covered,
             vector<Support> &out) {
    auto range=s.regions[ref];
    int id=s.ref[ref], len=v[id].len;
    bool small=s.shortPairs();
    int margin=s.flank();
    vector<Byte> rec;
    vector<Mate> pairs;
    bool needFirst=!small || !covered[2*id];
    bool needLast=!small || !covered[2*id+1];
    bool scan=needLast && (len<=2*margin || range.first==range.last);
    for(int k=0;k<(scan||!needLast?1:2);k++){
        if(!scan && !k && !needFirst)continue;
        Reader f(s.path,k==0?range.first:range.last);
        for(;;) {
            int l=f.number();
            if(l<32||l>67108864)break;
            rec.resize(l);
            if(!f.read(rec.data(),l))break;
            auto b=rec.data();
            int here=u32(b), pos=u32(b+4),mq=b[9],flags=b[14]+256*b[15];
            if(here!=ref || (!scan&&!k && pos>margin))break;
            if((flags&0xf04) || (pos>margin && pos<len-margin))continue;
            if(small) {
                int other=u32(b+20), matePos=u32(b+24);
                if((flags&8) || matePos<0 || other<0 || other>=int(s.ref.size()) || other==ref)continue;
                int dst=s.ref[other];
                if(dst<0||dst==id)continue;
                float weight=mq>=25 ? 1.f : mq>=10 ? .60f : .14f;
                if(min(matePos,v[dst].len-matePos)>margin)weight*=.70f;
                pairs.push_back({dst,matePos,pos,weight});
            } else if(mq>=20)splitLinks(rec,names,id,out);
        }
    }
    if(!pairs.empty())tally(pairs,margin,out);
}

struct Data {
    int readLength=0;
    bool paired=false;
    vector<Link> links;
};
Data load(const vector<Contig> &v,const string &manifest,const vector<unsigned char> &covered) {
    ifstream f(manifest);
    string dir=manifest.substr(0,manifest.rfind('/')+1),line;
    vector<Sample> samples;
    while(getline(f,line)){
        if(!line.empty()&&line.back()=='\r')line.pop_back();
        if(line.empty())continue;
        if(line=="-")return {};
        samples.emplace_back();
        samples.back().path=line.front()=='/'?line:dir+line;
    }
    if(samples.empty())return {};
    unordered_map<string,int> table;
    for(int i=0;i<int(v.size());++i)table[v[i].id]=i;
    #pragma omp parallel for schedule(dynamic)
    for(int k=0;k<int(samples.size());++k)
        if(samples[k].header(table)) samples[k].index(v);
    vector<double> best(v.size(),-1);
    vector<pair<int,int>> job(v.size(),{-1,-1});
    Data ret;
    for(int k=0;k<int(samples.size());++k){
        auto &s=samples[k];
        if(s.readLength>ret.readLength){
            ret.readLength=s.readLength; ret.paired=s.paired;
        }
        for(int j=0;j<int(s.regions.size());j++){
            int i=s.ref[j];
            if(i<0 || !s.regions[j].first)continue;
            double d=k<int(v[i].depth.size())?v[i].depth[k]:0;
            if(d>best[i]) {best[i]=d;job[i]={k,j};}
        }
    }
    vector<vector<Support>> hits(v.size());
    #pragma omp parallel for schedule(dynamic,4)
    for(int i=0;i<int(v.size());++i){
        auto [k,j]=job[i];
        if(k<0)continue;
        observe(samples[k],j,v,table,covered,hits[i]);
    }
    // Use the stronger direction to avoid counting both mates twice.
    map<pair<int,int>,array<double,2>> both;
    for(int a=0;a<int(v.size());++a){
        for(auto [b,w]:hits[a])both[minmax(a,b)][a>b]+=w;
    }
    for(auto &it:both) {
        auto [a,b]=it.first;
        auto [p,q]=it.second;
        double n=max(p,q)+.27*min(p,q);
        if(n<1.6)continue;
        double w=clamp(.42+.74*log(n/1.5),.42,2.35);
        ret.links.push_back({a,b,w});
    }
    return ret;
}
}
