#pragma once
#include "common.hpp"

constexpr int D4=136, D5=512;

// Index reverse-complement classes. For an i-mer class of a given GC
// count, null frequencies differ only by a palindrome multiplicity.
template<int K>
struct Alphabet {
    static constexpr int size=1<<(2*K);
    array<int,size> index, gc, mult;
    Alphabet() {
        int dim=0;
        for(int x=0;x<size;++x) {
            int rc=0,g=0;
            for(int i=0;i<K;i++){
                int z=(x>>(2*i))&3;
                rc=rc*4+3-z; g+=(z==1 || z==2);
            }
            if(x<=rc) {
                index[x]=index[rc]=dim;
                gc[dim]=g; mult[dim]=(x==rc ? 1 : 2); ++dim;
            }
        }
    }
};
inline const Alphabet<4> alpha4;
inline const Alphabet<5> alpha5;

template<int Dim>
struct Spectrum {
    array<float,Dim> freq;
    array<float,Dim> residual;
    double norm;
    template<int K>
    void describe(const Alphabet<K> &alpha, double gc) {
        double base[K+1];
        for(int g=0;g<=K;++g) base[g]=sqrt(pow(gc*.5,g)*pow((1-gc)*.5,K-g));
        norm=0;
        for(int i=0;i<Dim;i++){
            double x=sqrt(freq[i])-base[alpha.gc[i]]*(alpha.mult[i]==2?sqrt(2.):1.);
            residual[i]=x;
            norm+=x*x;
        }
    }
    void add(const Spectrum &o,double w) {
        for(int i=0;i<Dim;++i) freq[i]+=w*(o.freq[i]-freq[i]);
    }
    double distance(const Spectrum &o) const {
        float d=0;
        #pragma omp simd reduction(+:d)
        for(int i=0;i<Dim;++i){
            float z=residual[i]-o.residual[i]; d+=z*z;
        }
        // Attenuate changes in the strength of the signature.
        return max(0.,d-.55*sq(sqrt(norm)-sqrt(o.norm)));
    }
};

struct Profile {
    double length=0, gc=0, total=0, covLen=0, fano=0;
    Spectrum<D4> tetra;
    Spectrum<D5> penta;
    vector<double> depths, shape;

    void normalize() {
        total=accumulate(depths.begin(),depths.end(),0.);
        shape.resize(depths.size());
        for(size_t j=0;j<depths.size();++j) shape[j]=sqrt(depths[j]/max(1.e-12,total));
        tetra.describe(alpha4,gc);
        penta.describe(alpha5,gc);
    }
    void init(const Contig &c) {
        length=covLen=max(1,c.len);
        uint32_t raw[1024]={};
        int good=0, n=0, g=0,valid=0;
        unsigned x=0;
        for(unsigned char ch:c.seq) {
            unsigned b=code[ch];
            if(b==4){good=0; continue;}
            x=(x*4+b)&1023;
            ++good; ++valid;
            g+=b==1||b==2;
            if(good>=5) { ++raw[x];++n; }
        }
        gc=(g+.5)/(valid+1.);
        tetra.freq.fill(0); penta.freq.fill(0);
        double inv=1./max(1,n);
        for(int i=0;i<1024;i++){
            double f=raw[i]*inv;
            penta.freq[alpha5.index[i]]+=f;
            tetra.freq[alpha4.index[i>>2]]+=f;
        }
        depths=c.depth;
        normalize();
        fano=accumulate(c.var.begin(),c.var.end(),0.)/max(.01,total);
    }
    // A collapsed repeat need not have the same copy number as the
    // main sequence. Reduce its leverage on the group's abundance.
    void absorb(const Profile &o,double fragment) {
        double w=o.length/(o.length+length);
        tetra.add(o.tetra,w); penta.add(o.penta,w);
        gc+=w*(o.gc-gc);
        length+=o.length;
        double x=abs(total-o.total)/max(.1,total);
        double tol=.04+sqrt(2.75*fragment/(max(1.,total)*o.covLen));
        double weight=o.covLen*min(1.,sq(tol/max(.0001,x)));
        covLen+=weight;
        for(size_t i=0;i<depths.size();i++)depths[i]+=(o.depths[i]-depths[i])*weight/covLen;
        fano+=(o.fano-fano)*weight/covLen;
        normalize();
    }
};
