#pragma once
#include "spectra.hpp"
#include "homology.hpp"

struct Evidence {
    double composition, gcDeviation, depthDeviation, direction, score;
};
struct Model {
    int m;
    double fragment=215;
    double independent=.007;  // library-specific noise floor
    double bias=.016;         // common depth noise floor

    // Compare square-root depth vectors in polar coordinates. A change
    // in copy number changes the norm while preserving the direction.
    Evidence compare(const Profile &a,const Profile &b,double link) const {
        double inv=1/a.length+1/b.length;
        double effectiveLength=1/inv;
        double x=a.total,y=b.total;
        double delta=sq(sqrt(x)-sqrt(y))*4;
        double noiseA=fragment/a.covLen;
        double noiseB=fragment/b.covLen;
        double sd2=noiseA+noiseB+sq(bias)*.5*(x+y);
        double scatter=1.+.25*clamp(max(a.fano,b.fano)-2.,0.,5.);
        double depthDeviation=delta/(sd2*scatter);
        double direction=0;
        if(m>1 && x>0 && y>0) {
            for(int k=0;k<m;++k) direction+=sq(a.shape[k]-b.shape[k]);
            direction*=4/(noiseA/x+noiseB/y+sq(independent));
        }
        if(link==0 && direction>55+3*m) return {0,0,depthDeviation,direction,-1.e9};
        double gcDeviation=sq(a.gc-b.gc)/(.000055+10*inv);
        double d4=a.tetra.distance(b.tetra);
        double ds=.55*d4+.24*a.penta.distance(b.penta);
        double wordDeviation=ds/(.00022+76*inv);
        double wordLoss=4.4*log(max(.64,wordDeviation));
        // High-amplitude signatures can stay well aligned even in
        // regions whose absolute word frequencies have shifted.
        double alignment=sqrt(a.tetra.norm*b.tetra.norm);
        if(effectiveLength>12000 && d4<.13*alignment && wordDeviation>1)
            wordLoss-=min(1.45,12.*(.13-d4/alignment))*unit(wordDeviation-1.);
        double gcLoss=1.2*log1p(gcDeviation);
        double depthLoss=2.3*log1p(depthDeviation/4);
        double directionLoss=(2.1+.52*min(m,5))*log1p(direction/5*min(1.,4./max(1,m-1)));
        bool multi=m>1 && x>0 && y>0;
        double weight=clamp(1.4+1.7*log(effectiveLength/2000),-.8,6.2);
        if(multi) weight+=min(3.,.8*(m-1))*unit(sqrt(min(x,y)*effectiveLength/fragment)/10);
        double bonus=0;
        // Allow a near-integer copy ratio for short pieces when the
        // relative contributions of the libraries also agree.
        if(m>=3 && y>0 && x>1.60*y && x<10.3*y && a.length<22000 && direction<3.*(m-1)){
            double ratio=x/y,nearest=floor(ratio+.5);
            if(abs(log(ratio/nearest))<.19) {
                depthLoss=min(depthLoss,3.25+.3*log(ratio)+.7*sq((ratio-nearest)/(.14*nearest)));
            }
        }
        if(link>0) {
            bonus=6*min(1.,link)+2.1*log1p(max(0.,link-1));
            if(a.length<30000 && link>.22) {
                double rel=unit(.5+link*.65);
                // Fragments of repeated regions can have different
                // composition as well as elevated coverage.
                wordLoss-=rel*.48*max(0.,wordLoss-1);
                gcLoss-=rel*.46*max(0.,gcLoss-1);
                if(x>1.3*y && x<20*y)
                    depthLoss=min(depthLoss,3.1+.32*log(x/y)+1.5*(1-rel));
            }
        }
        double size=unit((a.length-450000)/1200000);
        double loss=wordLoss+gcLoss+depthLoss+directionLoss;
        double score=weight+bonus-loss-size*2.6;
        if(a.length>25000 && (depthDeviation>22 || direction>21+2*m))
            score-=.25*max(depthDeviation-22,direction-21-2*m);
        // Clear disagreement on a well sampled library profile is
        // stronger evidence than local sequence shared by two strains.
        if(link>0 && direction>16+3*m)score-=min(20.,(direction-16-3*m)*.23);
        return {wordDeviation,gcDeviation,depthDeviation,direction,score};
    }
};

struct Choice {
    double score=-1e10, alt=-1e10, link=0;
    int best=-1;
    void offer(double x,int j,double s) {
        if(x>score){alt=score;score=x;best=j;link=s;}
        else if(x>alt) alt=x;
    }
};

class Clusterer {
    const vector<Link> &links;
    Model model;
    int n;
    vector<int> owner,active,rank;
    vector<Profile> p;
    vector<Interior> signature;
    vector<vector<pair<int,double>>> neighbours;

    // Consolidate links on the current partition. The lower-ranked
    // (smaller) endpoint proposes to the higher-ranked endpoint.
    void refresh() {
        for(int i=0;i<n;++i) {
            int k=owner[i];
            while(owner[k]!=k) k=owner[k];
            owner[i]=k;
        }
        active.erase(remove_if(active.begin(),active.end(),[&](int i){return i!=owner[i];}),active.end());
        sort(active.begin(),active.end(),[&](int a,int b){
            return p[a].length!=p[b].length ? p[a].length>p[b].length : a<b;
        });
        for(int i=0;i<int(active.size());i++){
            rank[active[i]]=i;neighbours[active[i]].clear();
        }
        for(auto &e:links){
            int a=owner[e.a],b=owner[e.b];
            if(a==b)continue;
            if(rank[a]<rank[b])swap(a,b);
            neighbours[a].emplace_back(rank[b],e.support);
        }
        for(int i:active) {
            auto &nx=neighbours[i];
            sort(nx.begin(),nx.end());
            int j=0;
            for(auto [id,w]:nx){
                if(j>0 && nx[j-1].first==id) nx[j-1].second+=w;
                else nx[j++]={id,w};
            }
            nx.resize(j);
        }
    }

    struct Candidate {
        double depthRoot, gc, invLength, invCov;
        int place;
    };
    vector<Candidate> index;
    double maxInvCov;

    // Index the largest representatives once per round. The abundance
    // range permits early rejection before touching the word profiles.
    void buildIndex(int pass) {
        double minLength=pass==0?16000:pass==1?35000:10000;
        if(pass==2 && active.size()>1024)
            minLength=clamp(p[active[1024]].length,10000.,90000.);
        index.clear(); maxInvCov=0;
        for(int i=0;i<int(active.size()) && i<8192;++i) {
            const auto &a=p[active[i]];
            if(a.length<minLength)break;
            index.push_back({sqrt(a.total),a.gc,1/a.length,1/a.covLen,i});
            maxInvCov=max(maxInvCov,1/a.covLen);
        }
        sort(index.begin(),index.end(),[](Candidate a,Candidate b) {
            return tie(a.depthRoot,a.place)<tie(b.depthRoot,b.place);
        });
    }

    Choice choose(int i,int pass) const {
        auto &a=p[i];
        Choice best;
        for(auto [pos,link]:neighbours[i]){
            int j=active[pos];
            auto x=model.compare(a,p[j],link);
            best.offer(x.score,j,link);
        }
        if(pass==0 && a.length<10000) return best;
        if(pass==1 && a.length<5000) return best;
        double root=sqrt(a.total),inv=1/a.covLen;
        // (u+d)^2 <= 2*u^2 + 2*d^2 bounds the search radius
        // for the second, pair-specific depth test below.
        double radius=sqrt(9*model.fragment*(inv+maxInvCov)+.004*a.total);
        bool copies=pass==2 && model.m>=3 && a.length<22000;
        double low=copies?min(root-radius,root*.31):root-radius;
        auto first=lower_bound(index.begin(),index.end(),low,[](const Candidate &x,double val){
            return x.depthRoot<val;
        });
        // No unlinked candidate can score above 9.2 - 4.4 log(.64).
        if(best.score<11.2) for(auto it=first;it!=index.end() && it->depthRoot<=root+radius;++it) {
            int t=it->place;
            if(t>=rank[i])continue;
            if(sq(a.gc-it->gc)>.0006+170*(1/a.length+it->invLength))continue;
            double noise=model.fragment*(inv+it->invCov);
            double other=sq(it->depthRoot);
            if(4*sq(root-it->depthRoot)>35*(noise+.00015*(a.total+other)) &&
               !(copies && a.total>1.6*other && a.total<10.3*other))continue;
            auto &edges=neighbours[i];
            auto e=lower_bound(edges.begin(),edges.end(),pair<int,double>{t,0});
            if(e!=edges.end() && e->first==t)continue;
            int j=active[t];
            auto x=model.compare(a,p[j],0);
            best.offer(x.score,j,0);
        }
        if(best.best>=0 && best.score>=-4 && a.length>=45000 &&
           signature[i].redundant(signature[best.best],a.length))return {};
        return best;
    }

    bool accept(const Profile &frag,const Choice &c,int pass) const {
        if(c.best<0)return false;
        if(c.score-c.alt<(pass==0?.25:pass==1?1.25:2.) && c.score<5.5)return false;
        if(pass==0)return c.score>=3.9;
        if(pass==1)return c.score>=2.1;
        if(model.m==1 && c.link==0 && frag.length<3000)return c.score>=1.2;
        if(c.score>=.15)return true;
        if(c.score-c.alt<=5 || c.score< -3.8)return false;
        // Relax composition requirements only for isolated, distinctive
        // matches. Check abundance again, including possible repeats.
        const auto &b=p[c.best];
        auto ev=model.compare(frag,b,c.link);
        if(model.m>=3 && c.score>=-2.7 && frag.length<22000 &&
           frag.total>1.6*b.total && frag.total<10.3*b.total &&
           ev.direction<2.3*(model.m-1) && ev.composition<2.6 && ev.gcDeviation<8)return true;
        if(b.length<=80000 || b.length<=frag.length*3)return false;
        if(model.m>=3 && c.score>=-2.2 && ev.direction<3.*(model.m-1) && ev.depthDeviation<6 && ev.composition<5)
            return true;
        return frag.length>=15000 && ev.direction<1.8*model.m && ev.depthDeviation<1. &&
               ev.gcDeviation<12 && ev.composition<6;
    }

    // Compute proposals on a snapshot. Serialize only the joins,
    // checking them against any intervening changes of the target.
    int step(int pass) {
        refresh();
        buildIndex(pass);
        vector<Choice> options(active.size());
        #pragma omp parallel for schedule(dynamic,16)
        for(int a=1;a<int(active.size());++a)
            options[a]=choose(active[a],pass);
        vector<int> proposals;
        for(int a=1;a<int(active.size());++a)
            if(accept(p[active[a]],options[a],pass))proposals.push_back(a);
        sort(proposals.begin(),proposals.end(),[&](int a,int b){
            double x=options[a].score,y=options[b].score;
            return x!=y?x>y:a<b;
        });
        vector<int> used(n);
        int joins=0;
        for(int a:proposals) {
            int i=active[a],j=options[a].best;
            if(used[i]||owner[j]!=j)continue;
            auto ev=model.compare(p[i],p[j],options[a].link);
            double required=pass==0 ? 3. : pass==1 ? 1. : min(0.,options[a].score-.4);
            if(ev.score<required)continue;
            if(used[j] && p[i].length>=45000 && signature[i].redundant(signature[j],p[i].length))continue;
            owner[i]=j; used[j]=1;
            p[j].absorb(p[i],model.fragment);
            signature[j].join(signature[i]);
            ++joins;
        }
        return joins;
    }
public:
    Clusterer(const vector<Contig>& v,const vector<Link>& edges, Model m):
        links(edges),model(m),n(v.size()),owner(n),active(n),rank(n),
        p(n),signature(n),neighbours(n) {
        iota(active.begin(),active.end(),0);
        owner=active;
        vector<uint32_t> blocks(n+1);
        for(int i=0;i<n;++i)blocks[i+1]=blocks[i]+(v[i].len+8191)/8192;
        #pragma omp parallel for schedule(dynamic)
        for(int i=0;i<n;i++){
            p[i].init(v[i]);
            signature[i].init(v[i].seq,blocks[i]);
        }
    }
    vector<int> run() {
        for(int pass=0;pass<3;++pass)
            for(int r=0;r<12;++r)
                if(!step(pass))break;
        refresh();
        return owner;
    }
};
