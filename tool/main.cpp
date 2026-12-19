#include "cluster.hpp"
#include "ends.hpp"
#include "alignments.hpp"

// A BAM header sample normally supplies the observation length. When
// alignments are absent, use a conservative wider error model for
// assemblies with very smooth depth on short contigs and few end links.
double estimateFragment(const vector<Contig> &input,const alignments::Data &bam,
                        const vector<unsigned char> &covered){
    if(bam.readLength>0)
        return max(80.,(bam.paired?1.45:1.1)*bam.readLength);
    int measured=0, smooth=0;
    double bp=0,large=0;
    for(auto &c:input){
        bp+=c.len;
        if(c.len>=700000)large+=c.len;
        if(c.len<3000 || c.len>60000)continue;
        double x=accumulate(c.depth.begin(),c.depth.end(),0.);
        double v=accumulate(c.var.begin(),c.var.end(),0.);
        if(x>=3 && v>0) {++measured; smooth+=v<.65*x;}
    }
    if(count(covered.begin(),covered.end(),1)<.25*covered.size()){
        if(measured>=4 && smooth>.60*measured)return 9000.;
        if(large>.68*bp && smooth*2>=measured)return 4800.;
    }
    return 215.;
}

int main(int argc,char **argv) try {
    if(argc!=6) return 2;
    omp_set_num_threads(max(1,atoi(argv[5])));
    Assembly assembly(argv[1]);
    auto v=readInput(assembly,argv[2]);
    vector<unsigned char> covered(2*v.size());
    auto links=ends::build(v,covered);
    Model m{int(v.front().depth.size())};
    auto bam=alignments::load(v,argv[3],covered);
    links.insert(links.end(),bam.links.begin(),bam.links.end());
    m.fragment=estimateFragment(v,bam,covered);
    auto label=Clusterer(v,links,m).run();
    ofstream out(argv[4]);
    for(int i=0;i<int(v.size());++i) out<<v[i].id<<'\t'<<'C'<<label[i]+1<<'\n';
    out.close();
    return !out;
} catch(const exception &e) {
    cerr<<"CairnWeave: "<<e.what()<<"\n";
    return 1;
}
