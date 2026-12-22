// Two equal primitive masses at 24 and 120. C++17 with assertions.
#define OCTMULTIFIVESEVEN_INCLUDE
#include "octmultifiveseven.cc"
namespace equal120 {
using namespace norm120;
using norm120::Class;
using norm120::Profile;
using seven120::Candidates;
using Row=PS::Col;
constexpr Profile target=
    {256,192,64,64,192,256,0,256,0,128,128,128,128,0,256,0,-96};

// Integral image of d+2 W_4 under the local Weyl matrix.
static void span_test(Stable& H,const Basis& B){
    Tri<64> G(64);
    for(auto& a:B)for(auto& b:basis)for(int h=0;h<8;h++){
        RowU<64> r{};
        for(int g=0;g<8;g++){
            F z=times2(b,act(g^h,a),64);
            for(int j=0;j<8;j++)r[8*g+j]=z[j];
        }
        G.add(r);
    }
    RowU<64> r{};
    for(int g=0;g<8;g++){
        F c=Space::cv(H.P[0].p[g].divide(12)),ic=power(c,383,64);
        assert(times2(ic,c,64)==one);
        int b=sign(4,g);
        F x=(2+2*b+32*(g==0))*one;
        F d=residue(times2(x,ic,64)+(2*b)*one,64);
        for(int j=0;j<8;j++)r[8*g+j]=d[j];
    }
    assert(!G.add(r));
}

struct Search:angle120::Joint {
    using angle120::Joint::Joint;
    ll before[2]{},after[2]{},counts[10]{};
    // x coordinates in the order 1,5,2,6,3,7,4.
    static bool pure(const Row& r,int x){
        for(int i=14;i<20;i++)if(r[i])return false;
        return abs(r[20])==x;
    }
    static void basic(const Row& r){
        assert(!r[14]&&!r[15]&&!r[18]&&!r[19]);
        for(int i:{16,17})assert(!r[i]||abs(r[i])==16);
    }
    bool first_support(){
        int length=0,overlap=0,zero=0,z3=0;
        bool small=false,half=false,twice=false,clear=false;
        for(int k:ids){
            auto& e=pool[k];auto& r=e.r;
            assert(r[4]==32||r[4]==64);
            small|=r[4]==64;
            assert(!r[5]||abs(r[5])==32);
            length+=e.s;if(r[5])overlap+=e.s;
            if(!e.v)zero+=e.s;
            half|=e.v==6;twice|=e.v==8;
            clear|=!r[7+4];
            if(!r[5])z3+=e.s*r[4]*r[7+4];
        }
        if(zero){
            assert(zero==4||zero==8);
            if(zero==4)for(int k:ids)if(!pool[k].v)assert(!pool[k].r[1]);
            assert(!small&&length==8);counts[zero==8?0:1]++;return false;
        }
        if(small){
            auto& e=pool[ids[0]];
            assert(ids.size()==1&&e.s==2&&Survey::mask(e.r)==24);
            assert(e.v==4||e.v==8);counts[2]++;return false;
        }
        assert(length==8&&(overlap==0||overlap==4||overlap==8));
        assert(clear);
        if(half){
            int n=0,which=-1;
            for(int k:ids){
                auto& e=pool[k];auto& r=e.r;basic(r);
                assert(e.v==6&&bool(r[16])!=bool(r[17]));
                int j=r[16]?2:3;
                if(which<0)which=j;
                assert(j==which&&!X.x[j]);
                if(r[20]){assert(abs(r[20])==8);n+=e.s;}
            }
            assert(n==4&&overlap<=4);counts[3]++;return false;
        }
        if(overlap==4){
            for(int k:ids){
                auto& e=pool[k];auto& r=e.r;
                assert((e.v==4&&pure(r,4))||(r[5]&&e.v==8&&pure(r,8)));
            }
            assert(!z3);counts[4]++;return true;
        }
        if(overlap==8&&ids.size()==2){
            for(int k:ids){
                auto& e=pool[k];
                assert(e.s==4&&Survey::mask(e.r)==152);
                assert((e.v==4&&pure(e.r,4))||(e.v==8&&pure(e.r,8)));
            }
            assert(pool[ids[0]].v==4||pool[ids[1]].v==4);
            counts[5]++;return false;
        }
        assert(!twice);
        int bits=-1;
        for(int k:ids){
            auto& e=pool[k];auto& r=e.r;basic(r);
            assert(e.v==4&&abs(r[20])==4);
            int u=bool(r[16])+2*bool(r[17]);
            if(bits<0)bits=u;
            assert(bits==u);
            if(u&2)assert(!X.x[3]);
        }
        if(overlap)assert(ids.size()==1);
        counts[overlap?6:7]++;return false;
    }
    void second_support(){
        int len=0,z7=0,n0=0;
        for(int k:ids){
            auto& e=pool[k];auto& r=e.r;
            if(r[4])continue;
            assert(abs(r[5])==32);len+=e.s;z7+=e.s*r[5]*r[7+5];
            if(e.v){assert(e.v==4&&pure(r,4));continue;}
            assert(e.s==4&&!r[18]&&!r[19]);
            assert(abs(r[20])==2||abs(r[20])==6);
            bool a=abs(r[14])==8&&!r[15]&&!r[17]&&(!r[16]||abs(r[16])==16);
            bool b=abs(r[15])==8&&!r[14]&&!r[16]&&(!r[17]||abs(r[17])==16);
            assert(a||b);n0+=e.s;
        }
        assert(len==4&&!z7);counts[n0?8:9]++;
    }
    void visit(int d,int start,const block120::Gram& remain){
        assert(++calls<limit);
        int i=first[d];
        if(!remain[i][2]){
            ++before[d];if(!test(i))return;
            ++after[d];
            if(d)second_support();
            else if(first_support())visit(1,start,remain);
            return;
        }
        if(d)while(start<int(pool.size())&&pool[start].r[first[0]])++start;
        for(int k=start;k<int(pool.size());k++){
            auto& x=pool[k];if(!x.r[i])return;
            if(x.g[i][2]>remain[i][2])continue;
            auto r=remain;bool ok=true;
            for(int l=0;l<7;l++)if(!subtract(r[l],x.g[l])){ok=false;break;}
            if(!ok)continue;
            ids.push_back(k);visit(d,k,r);ids.pop_back();
        }
    }
};
struct Work {
    Candidates all;
    ll total=0,seen=0,rows=0,retained=0;
    ll before[2]{},after[2]{},counts[10]{};
    int maxrows=0,maxwalk=0;
    set<Profile> pending;
    set<Basis> orders;
    bool exclude(const Basis& B,const Spec& a,Vac& V,const vector<Class>& opts){
        ++total;if(profile(a)!=target)return false;
        ++seen;
        Stable H(a,0,V);Space S(4,H);assert(S.lambda()&&S.gamma());
        Restrict R(H,B);assert(!R.fail);
        auto units=Lists::base(R.A,opts);assert(!units.empty());
        for(auto& t:units)assert(t.at5);
        for(auto& t:all.list(R.A,0,254))assert(t.sg==32&&!t.lead);
        for(int n:{1,2})for(int m:{24,152})for(auto& t:all.list(R.A,n,m)){
            assert(t.sg==8||t.sg==16);if(t.lead)assert(t.sg==8);
        }
        span_test(H,B);
        contact120::Primitive primitive(S,B,4,5);
        for(auto [p,q]:primitive.good)if(p!=q){
            assert(!p||!q);assert(p+q==4||p+q==8);
        }
        RowSpace X(a,S,B);All A(X);A.rec();
        assert(A.calls<A.stop&&int(X.out.size())<A.limit);
        assert((A.active==vector<int>{4,5})&&A.val==12);
        assert(abs(X.x[0])==8&&abs(X.y[1])==8);
        for(int i=0;i<6;i++){
            if(i!=0&&i!=3)assert(!X.x[i]);
            if(i!=1)assert(!X.y[i]);
        }
        maxrows=max(maxrows,A.calls);rows+=X.out.size();
        Search J(X,A);for(int i:J.v)assert(J.masks[i]==17);
        Extra signs(X,B);
        for(auto& e:J.pool)if(e.r[4]==32&&e.r[5]==32&&e.s==4&&Survey::mask(e.r)==152&&
            ((e.v==4&&Search::pure(e.r,4))||(e.v==8&&Search::pure(e.r,8))))assert(signs.pos(e.r));
        assert(J.first[0]==4&&J.first[1]==5);
        J.visit(0,0,X.goal);maxwalk=max(maxwalk,J.calls);
        for(int i=0;i<2;i++){before[i]+=J.before[i];after[i]+=J.after[i];}
        for(int i=0;i<10;i++)counts[i]+=J.counts[i];
        return true;
    }
    bool keep(const Basis& B,Odd&,const Spec& a,Vac& V,
              const vector<Class>& opts,pair120::Work&){
        if(exclude(B,a,V,opts))return false;
        ++retained;orders.insert(B);pending.insert(profile(a));return true;
    }
    void report()const{
        cout<<"Equal masses "<<total<<" tested "<<seen<<" rows "<<rows<<endl;
        for(int i=0;i<2;i++)cout<<"Equal stage "<<i+1<<" "<<before[i]<<" "<<after[i]<<endl;
        cout<<"Equal shapes";for(ll k:counts)cout<<" "<<k;
        cout<<" work "<<maxrows<<" "<<maxwalk<<endl;
        cout<<"Equal survivors "<<retained<<" profiles "<<pending.size()<<" orders "<<orders.size()<<endl;
    }
};
}
#ifndef OCTMULTIFIVEEQUAL_INCLUDE
int main(){
    using namespace fivecase;
    prepare();six120::C.init();next120::cuts("octmultinext.txt");
    Coarse c(4,0);Filter F;
    plus120::Work W;pair120::Work P;contact120::Work T;
    oddpair120::Work U;phase120::Work Z;block120::Work M;angle120::Work A;norm120::Work N;triple120::Work D;seven120::Work G;equal120::Work E;
    for(auto& B:c.O){
        auto z=c.search(B);if(z.empty())continue;
        Odd L(4,0,B);
        for(auto& a:z){
            auto opts=F.pass(L,a);if(opts.empty())continue;
            F.orders.insert(B);
            if(!W.exclude(B,L,a,F.V)&&P.keep(B,a,F.V,opts)&&
               T.keep(B,L,a,F.V,opts,P)&&U.keep(B,L,a,F.V,opts,P)&&
               Z.keep(B,L,a,F.V,opts,P)&&M.keep(B,L,a,F.V,opts,P)&&A.keep(B,L,a,F.V,opts,P)&&
               N.keep(B,L,a,F.V,opts,P)&&D.keep(B,L,a,F.V,opts,P)&&
               G.keep(B,L,a,F.V,opts,P))
                E.keep(B,L,a,F.V,opts,P);
        }
    }
    c.report();F.report();fiveunits::Trace().check(F.single);
    W.report();P.report();T.report();U.report();Z.report();M.report();A.report();N.report();D.report();G.report();E.report();
}
#endif
