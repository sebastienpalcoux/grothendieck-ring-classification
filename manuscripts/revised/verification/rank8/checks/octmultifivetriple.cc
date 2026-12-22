// Three active eighth-rotation columns at dyadic valuation six.
// Compile with assertions enabled. The contact bound is checked separately.
#define OCTMULTIFIVENORM_INCLUDE
#include "octmultifivenorm.cc"
namespace triple120 {
using namespace norm120;
using norm120::Class;
using norm120::Profile;
constexpr Profile profile3=
    {224,256,0,192,64,128,128,256,0,128,128,128,128,-128,192,0,-32};

// Record the first support and whether the second meets it.
struct Triples:angle120::Joint{
    using angle120::Joint::Joint;
    ll tally[3]{},pass[3]{},patterns[3]{};
    void classify(){
        vector<int> p;for(int k:ids)if(pool[k].r[2])p.push_back(k);
        assert(p.size()==1||p.size()==2);
        auto& x=pool[p.front()];
        for(int k:p)assert(pool[k].v==4);
        if(x.s==2){
            assert(p.size()==1&&abs(x.r[2])==64&&Survey::mask(x.r)==20);
            ++patterns[0];return;
        }
        for(int k:p){
            auto& e=pool[k];
            assert(abs(e.r[2])==32&&abs(e.r[5])==32);
            if(p.size()==1)assert(e.s==8&&abs(e.r[4])==32);
            else assert(e.s==4&&!e.r[4]&&Survey::mask(e.r)==150);
        }
        ++patterns[p.size()];
    }
    void walk(int d,int start,const block120::Gram& remain){
        assert(++calls<limit);
        if(d==3){classify();return;}
        int i=first[d];
        if(!remain[i][2]){
            ++tally[d];
            if(!test(i))return;
            ++pass[d];walk(d+1,start,remain);return;
        }
        while(start<int(pool.size())){
            bool ok=true;
            for(int j=0;j<d;j++)if(pool[start].r[first[j]])ok=false;
            if(ok)break;
            ++start;
        }
        for(int k=start;k<int(pool.size());k++){
            auto& x=pool[k];if(!x.r[i])return;
            if(x.g[i][2]>remain[i][2])continue;
            auto r=remain;bool ok=true;
            for(int l=0;l<7;l++)if(!subtract(r[l],x.g[l])){ok=false;break;}
            if(!ok)continue;
            ids.push_back(k);walk(d,k,r);ids.pop_back();
        }
    }
};

struct Work {
    Lists lists;
    ll total=0,seen=0,rows=0,retained=0;
    ll tally[3]{},pass[3]{},patterns[3]{};
    int maxrows=0,maxwalk=0;
    set<Profile> pending;
    set<Basis> orders;
    void contact(const Lattice& A,const vector<Class>& opts){
        set<oddpair120::Unit> base;
        for(auto& [m,z]:opts)if(A.contains(z))Lists::add(base,z,m,0);
        assert(!base.empty());
        for(auto& u:base)assert(u.code==162);
        for(int mask:{20,150,254})for(auto& u:lists.labels(A,1,mask))
            if(u.code==162)assert(mask==254&&(u.sg==8||u.sg==128));
    }
    bool exclude(const Basis& B,const Spec& a,Vac& V,
                 const vector<Class>& opts){
        ++total;if(profile(a)!=profile3)return false;
        ++seen;
        Stable H(a,0,V);Space S(4,H);assert(S.lambda()&&S.gamma());
        Restrict R(H,B);assert(!R.fail);
        contact(R.A,opts);
        RowSpace X(a,S,B);All A(X);A.rec();
        assert(A.calls<A.stop&&int(X.out.size())<A.limit);
        assert((A.active==vector<int>{2,4,5})&&A.val==14);
        maxrows=max(maxrows,A.calls);rows+=X.out.size();
        Triples J(X,A);
        assert(J.masks[2]==3&&J.masks[4]==33&&J.masks[5]==17);
        J.walk(0,0,X.goal);
        maxwalk=max(maxwalk,J.calls);
        for(int i=0;i<3;i++){
            tally[i]+=J.tally[i];pass[i]+=J.pass[i];patterns[i]+=J.patterns[i];
        }
        return true;
    }
    bool keep(const Basis& B,Odd&,const Spec& a,Vac& V,
              const vector<Class>& opts,pair120::Work&){
        if(exclude(B,a,V,opts))return false;
        ++retained;orders.insert(B);pending.insert(profile(a));return true;
    }
    void report()const{
        cout<<"Triple profiles "<<total<<" tested "<<seen<<" rows "<<rows<<endl;
        for(int i=0;i<3;i++)cout<<"Triple stage "<<i+1<<" "<<tally[i]<<" "<<pass[i]<<endl;
        cout<<"Triple shapes";for(ll t:patterns)cout<<" "<<t;
        cout<<" work "<<maxrows<<" "<<maxwalk<<endl;
        cout<<"Triple survivors "<<retained<<" profiles "<<pending.size()<<" orders "<<orders.size()<<endl;
    }
};
}
#ifndef OCTMULTIFIVETRIPLE_INCLUDE
int main(){
    using namespace fivecase;
    prepare();six120::C.init();next120::cuts("octmultinext.txt");
    Coarse c(4,0);Filter F;
    plus120::Work W;pair120::Work P;contact120::Work T;
    oddpair120::Work U;phase120::Work Z;block120::Work M;angle120::Work A;norm120::Work N;triple120::Work D;
    for(auto& B:c.O){
        auto z=c.search(B);if(z.empty())continue;
        Odd L(4,0,B);
        for(auto& a:z){
            auto opts=F.pass(L,a);if(opts.empty())continue;
            F.orders.insert(B);
            if(!W.exclude(B,L,a,F.V)&&P.keep(B,a,F.V,opts)&&
               T.keep(B,L,a,F.V,opts,P)&&U.keep(B,L,a,F.V,opts,P)&&
               Z.keep(B,L,a,F.V,opts,P)&&M.keep(B,L,a,F.V,opts,P)&&A.keep(B,L,a,F.V,opts,P)&&
               N.keep(B,L,a,F.V,opts,P))
                D.keep(B,L,a,F.V,opts,P);
        }
    }
    c.report();F.report();fiveunits::Trace().check(F.single);
    W.report();P.report();T.report();U.report();Z.report();M.report();A.report();N.report();D.report();
}
#endif
