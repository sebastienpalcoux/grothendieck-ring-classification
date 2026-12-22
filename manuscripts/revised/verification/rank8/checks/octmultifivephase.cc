// Off-induction parity, signatures, and the one-column test.
// Continue octmultifiveodd.cc. Compile with C++17, assertions enabled.
#define OCTMULTIFIVEODD_INCLUDE
#include "octmultifiveodd.cc"

namespace phase120 {
using namespace contact120;
using pair120::Class;
using pair120::Profile;
using pair120::Probe;
using oddpair120::Lists;
using oddpair120::Projection;

constexpr Profile profiles[]={
    {256,256,0,0,256,128,128,256,0,256,0,128,128,-128,256,64,-64},
    {256,256,0,128,128,128,128,128,128,256,0,256,0,-128,256,128,-128},
    {192,256,0,192,64,128,128,256,0,128,128,256,0,-128,128,0,-96},
    {224,128,128,256,0,128,128,256,0,256,0,128,128,-128,192,0,-32},
    {224,256,0,128,128,128,128,256,0,256,0,128,128,-128,192,0,-96},
    {224,256,0,192,64,128,128,256,0,128,128,256,0,-128,192,0,-96}
};

struct Walk:Probe {
    Projection& R;
    Gate& M;
    int mode;
    ll projected=0,signed_cases=0;
    Walk(PS& P,int j,int flags,Projection& R,Gate& M,int mode):
        Probe(P,2,j,flags),R(R),M(M),mode(mode){
        if(mode>=2)assert(h1==1);
        limit=4000000;
    }
    // Two local tests which use just the rows meeting the first support.
    bool local(){
        for(int h:ids)fill(pool[h]);
        for(int t=0;t<3*ns;t+=3){
            Z a=base.sig[t]+base.sig[t+1],b=base.sig[t]-base.sig[t+2];
            for(int h:ids){
                auto& r=pool[h].sig;
                a=a+r[t]+r[t+1];b=b+r[t]-r[t+2];
            }
            if(!a.div(m)||!b.div(m))return false;
        }
        return true;
    }
    bool sign_case(){
        if(ids.size()!=2)return false;
        for(int k:ids){
            auto& x=pool[k];
            if(x.s!=4||x.v||abs(x.r[i])!=32||abs(x.r[j])!=32||
                       Survey::mask(x.r)!=102)return false;
        }
        if(Gate::match(pool[ids[0]].r,pool[ids[1]].r))
            assert(!M.possible({8,0,254}));
        return true;
    }
    void search(int start,OrbitCost left,Probe::Bounds cap){
        if(++visited>limit)return;
        int l=left[0]?0:3;
        if(!left[0]){
            if(mode>=2){
                if(R.excludes(*this)){projected++;return;}
                if(!local())return;
                if(left[3]){sol=1;return;}
            }
            if(!left[3]){
                visit();if(!sol)return;
                if(M.removes(*this)){sol=0;return;}
                if(mode==1&&sign_case()){sol=0;signed_cases++;}
                return;
            }
        }
        for(int k=start;k<int(pool.size());k++){
            auto& x=pool[k];
            if(!x.cost[l]||x.cost[0]>left[0]||x.cost[3]>left[3])continue;
            auto u=left;for(int h=0;h<6;h++)u[h]-=x.cost[h];
            if((!u[0]&&(u[1]||u[2]))||(!u[3]&&(u[4]||u[5])))continue;
            auto v=cap;bool ok=true;
            for(int h=0;h<28;h++)if((v[h]-=x.cap[h])<0){ok=false;break;}
            if(!ok)continue;
            ids.push_back(k);search(k,u,v);ids.pop_back();
            if(sol||visited>=limit)return;
        }
    }
};

struct Work {
    ExtraBounds tags;
    Survey survey;
    Lists L;
    ll count[6]{},rows[6]{},removed[6]{},retained=0,total=0;
    ll parity=0,overlap=0,projected=0,signed_cases=0;
    set<Profile> pending;
    set<Basis> orders;

    bool exclude(const Basis& B,const Spec& a,Vac& V,
                 const vector<Class>& opts,pair120::Work& P){
        ++total;
        Profile p=profile(a);
        int k=find(begin(profiles),end(profiles),p)-begin(profiles);
        if(k==6)return false;
        ++count[k];
        int j=p[8]?3:p[10]?4:5;
        assert(tags.tests[p][0]);
        Stable H(a,0,V);Space S(4,H);assert(S.lambda()&&S.gamma());
        Restrict R(H,B);assert(!R.fail);
        Gate G(survey,P.angles,R.A,a,opts,2,j,1);
        set<oddpair120::Unit> v;
        for(auto& [m,z]:opts)if(R.A.contains(z))Lists::add(v,z,m,0);
        assert(!v.empty());
        oddpair120::List beta(v.begin(),v.end());
        Projection Y(L,R.A,a,P.angles,beta);
        PS X(a,4,0,S,B);
        int w=Active::val(X,2,j);
        Active A(X,2,j,1<<max(0,8-w/4));A.stop=2500000;A.rec(20,0);
        assert(A.calls<A.stop&&int(X.out.size())<A.limit);
        rows[k]+=X.out.size();
        if(!k){
            // Both rotations fix w = sum of the last four induction labels.
            for(int t:{1,2})for(int h:{0,4})
                assert((H.P[t].r[h]-Z{4*D}).div(1<<22));
            X.out.erase(remove_if(X.out.begin(),X.out.end(),[&](auto& r){
                X.X=r;Mat b=X.eval(1);Z z{};
                assert(!r[0]&&!r[1]);
                for(int g=4;g<8;g++)z=z+b[g]*S.L[1][g]*S.L[1][g];
                if(!z.div(128)){++parity;return true;}
                if(r[2]&&r[j]){
                    assert(abs(r[2])==64&&abs(r[j])==64);
                    ++overlap;return true;
                }
                return false;
            }),X.out.end());
        }
        int signs=P.signs.bits(R.A);
        if(k==1)assert(signs==164&&w==10);
        Walk Q(X,j,P.angles.covers(a,signs),Y,G,k);
        Q.search(0,Q.goal,Q.rem);
        assert(Q.visited<Q.limit);
        if(Q.sol)return false;
        projected+=Q.projected;
        signed_cases+=Q.signed_cases;
        ++removed[k];return true;
    }
    bool keep(const Basis& B,Odd&,const Spec& a,Vac& V,
              const vector<Class>& opts,pair120::Work& P){
        if(exclude(B,a,V,opts,P))return false;
        ++retained;pending.insert(profile(a));orders.insert(B);return true;
    }
    void report()const{
        for(int k=0;k<6;k++)cout<<"Phase "<<k+1<<" "<<count[k]<<" "<<rows[k]<<" "<<removed[k]<<endl;
        cout<<"Parity and overlap "<<parity<<" "<<overlap<<endl;
        cout<<"Signs and projections "<<signed_cases<<" "<<projected<<endl;
        cout<<"Phase tests "<<total<<" "<<retained<<" profiles "<<pending.size()<<" orders "<<orders.size()<<endl;
    }
};
}
#ifndef OCTMULTIFIVEPHASE_INCLUDE
int main(){
    using namespace fivecase;
    prepare();six120::C.init();next120::cuts("octmultinext.txt");
    Coarse c(4,0);Filter F;
    plus120::Work W;pair120::Work P;contact120::Work T;
    oddpair120::Work U;phase120::Work Z;
    for(auto& B:c.O){
        auto z=c.search(B);if(z.empty())continue;
        Odd L(4,0,B);
        for(auto& a:z){
            auto opts=F.pass(L,a);if(opts.empty())continue;
            F.orders.insert(B);
            if(!W.exclude(B,L,a,F.V)&&P.keep(B,a,F.V,opts)&&
               T.keep(B,L,a,F.V,opts,P)&&U.keep(B,L,a,F.V,opts,P))
                Z.keep(B,L,a,F.V,opts,P);
        }
    }
    c.report();F.report();fiveunits::Trace().check(F.single);
    W.report();P.report();T.report();U.report();Z.report();
}
#endif
