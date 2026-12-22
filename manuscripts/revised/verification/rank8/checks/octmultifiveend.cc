// Final dyadic profile at valuation six in the triquadratic field.
// Compile with C++17 and assertions enabled.
#define OCTMULTIFIVEEQUAL_INCLUDE
#include "octmultifiveequal.cc"
namespace end120 {
using namespace norm120;
using norm120::Class;
using norm120::Profile;
using Row=PS::Col;

// Adjacent test on the four induction positions with sign of type four negative.
bool row_test(RowSpace& X,const Col& r){
    X.X=r;
    assert(X.check(0)&&X.check(1)&&X.check(2));
    auto& f=X.S.L[1];
    Z a{},b{};
    for(int k=4;k<8;k++){
        a=a+X.column[2][k]*f[k];
        b=b+X.column[1][k]*f[k]*f[k];
    }
    if(!a.div(64)||!b.div(64))return false;
    a=a.divide(6);b=b.divide(6);
    return (a*a-b).div(2);
}

struct Search:angle120::Joint {
    using angle120::Joint::Joint;
    // Submultisets with common row ids.
    using Ids=vector<int>;
    map<Ids,vector<Ids>> left;
    vector<Ids> index;
    ll before[3]{},after[3]{},counts[16]{},joins=0;
    int weak=0;
    bool pure=false,mixed=false,witness=false;
    set<int> used;

    static int mask(const Row& r){return Survey::mask(r);}
    bool invalid(){
        for(int k:ids){
            auto& e=pool[k];
            if(!e.v&&count(ids.begin(),ids.end(),k)==1&&!(mask(e.r)&32))return true;
        }
        return false;
    }
    bool shell(int i,int l){
        int cost=0;
        for(int k:ids){
            auto& e=pool[k];if(!e.r[i])continue;
            if(abs(e.r[14+l])!=16||e.s*e.r[i]*e.r[i]>8192)return false;
            if(mask(e.r)&(1<<(l==4?2:3)))return false;
            cost+=e.s;
        }
        return cost==8&&X.a[l]==16&&!X.x[l];
    }
    void record(){
        if(invalid()){++counts[0];return;}
        int both=0,max1=0,max2=0,mark=0;
        bool shifted=false;
        for(int k:ids){
            auto& e=pool[k];auto& x=e.r;
            if(x[16]){
                assert(x[0]&&!x[2]&&abs(x[16])==16&&abs(x[19])==16);
                assert(e.s==4&&e.v==4&&mask(x)==150);
                for(int i:{14,15,17,18})assert(!x[i]);
                assert(abs(x[20])==4);
                assert(abs(x[0])==32);
                int rest=0;
                for(int j:ids)if(j!=k&&pool[j].r[0]){
                    auto& d=pool[j];auto& y=d.r;
                    assert(d.s==4&&d.v==4&&mask(y)==90);
                    assert(abs(y[0])==32&&!y[2]&&abs(y[17])==16&&abs(y[18])==16);
                    rest+=d.s;
                }
                assert(rest==4);
                for(int j:ids)if(pool[j].r[0])used.insert(j);
                ++counts[1];shifted=true;break;
            }
        }
        bool third=!shifted&&shell(0,4),fifth=!shifted&&shell(2,3);
        int contacts=third?2:(fifth?3:0);
        if(contacts){
            ++counts[contacts];
            // If no row on this column repeats, the masks suffice.
            // Otherwise any enlargement requires a self-dual orbit.
            bool repeat=false;
            for(int h:{0,2})if(h==0?third:fifth){
                set<int> doubled;
                for(int k:ids)if(pool[k].r[h]&&count(ids.begin(),ids.end(),k)>1){
                    assert(count(ids.begin(),ids.end(),k)==2);
                    doubled.insert(k);
                }
                assert(doubled.size()<=1);
                repeat|=!doubled.empty();
            }
            if(!repeat)return;
        }
        for(int k:ids){
            auto& e=pool[k];auto& x=e.r;
            int a=abs(x[0]),b=abs(x[2]),c=abs(x[5]),s=e.s,n=e.v;
            if(shifted&&a){assert(!b);continue;}
            if(!a&&!b)continue;
            int m=mask(x),l=count(ids.begin(),ids.end(),k);
            assert(!x[16]);
            if(a){assert((a==32||a==64)&&(!max1||a==max1));max1=a;}
            if(b){assert((b==32||b==64)&&(!max2||b==max2));max2=b;}
            if(max(a,b)==64)assert(s==2&&l==1);
            else used.insert(k);
            if(a&&b){
                assert(s>=4);both+=s;
                if(s*l==4)assert(s==4&&m==150&&n==4);
            }
            if((a&&third)||(b&&fifth)){
                assert(max(a,b)==32&&!both);
                continue;
            }
            if(!n||l==1)continue;
            if(s*l<8){
                assert(s==2&&l==2);
                assert((n==4&&m==(a?18:20))||(n==6&&m==66&&a));
                continue;
            }
            assert(n==4&&s*l==8);
            if(a){
                assert((s==2&&m==18)||(s==4&&(m==150||m==90)));
                if(m!=150){
                    assert(!c&&!b&&abs(x[20])==4);
                    for(int i:{14,15,16,18,19})assert(!x[i]);
                    if(!x[17])pure=true;
                    else{assert(abs(x[17])==16&&!X.x[3]&&m==90);mixed=true;}
                }
                mark|=1;
            }
            if(b){
                assert((s==2&&m==20)||(s==4&&m==150));
                if(s==2){assert(!c&&!a&&abs(x[20])==4);for(int i=14;i<20;i++)assert(!x[i]);}
                assert(!c||c==32);
                mark|=2;
            }
        }
        assert(!both||((both==4||both==8)&&max1==32&&max2==32));
        if(!contacts&&!shifted)++counts[4+both+mark];
    }
    void merge(const block120::Gram& rem){
        Ids key;
        for(int k:ids)if(pool[k].r[0])key.push_back(k);
        sort(key.begin(),key.end());
        auto it=left.find(key);if(it==left.end())return;
        for(auto& rs:it->second){
            ++joins;
            auto other=rem;bool ok=true;
            for(int k:rs){
                for(int l=0;l<7;l++)if(!subtract(other[l],pool[k].g[l])){ok=false;break;}
                if(!ok)break;
            }
            if(!ok)continue;
            auto n=ids.size();
            ids.insert(ids.end(),rs.begin(),rs.end());
            record();
            ids.resize(n);
        }
    }
    bool deeper(){
        for(int k:ids){
            auto& e=pool[k];int m=mask(e.r);
            if(e.v&&count(ids.begin(),ids.end(),k)>1&&m!=20&&m!=150)return true;
        }
        return false;
    }
    void run(int d,int start,const block120::Gram& rem){
        ++calls;assert(calls<100000000);
        int i=d==0?0:(d==1?2:5);
        if(!rem[i][2]){
            ++before[d];
            if(!test(i))return;
            ++after[d];
            if(!d){
                Ids key,other;
                for(int k:ids)(pool[k].r[2]?key:other).push_back(k);
                sort(key.begin(),key.end());
                left[key].push_back(other);
            }else if(d==1){
                if(deeper()){
                    witness=false;run(2,0,rem);
                    if(!witness)return;
                }
                merge(rem);
            }else if(complete())witness=true;
            return;
        }
        auto& order=index[d];
        for(int h=start;h<int(order.size());h++){
            int k=order[h];auto& x=pool[k];
            if(x.g[i][2]>rem[i][2])continue;
            auto r=rem;bool ok=true;
            for(int l=0;l<7;l++)if(!subtract(r[l],x.g[l])){ok=false;break;}
            if(!ok)continue;
            ids.push_back(k);run(d,h,r);ids.pop_back();
            if(d==2&&witness)return;
        }
    }
    void solve(Extra& E){
        index.resize(3);
        for(int k=0;k<int(pool.size());k++){
            auto& r=pool[k].r;
            if(r[0])index[0].push_back(k);
            if(r[2])index[1].push_back(k);
            else if(r[5])index[2].push_back(k);
        }
        for(int d:{0,1}){
            int i=d==0?0:2;
            stable_sort(index[d].begin(),index[d].end(),[&](int a,int b){return pool[a].g[i][2]>pool[b].g[i][2];});
            run(d,0,X.goal);
        }
        for(int k:used){
            auto& e=pool[k];if(E.pos(e.r))continue;
            assert(e.s==4&&e.v==4&&mask(e.r)==50&&!e.r[2]&&!(weak&3));
        }
    }
};

// All possible x rows of a position with nonzero CW_1.
// Use the last seven congruences of the triangular row system.
struct Contact {
    RowSpace& X;
    static constexpr int m=RowSpace::M;
    Tri<7> G{m};
    int tries=0,count=0;
    Contact(RowSpace& X):X(X){
        X.X={};
        for(int i=14;i<21;i++){
            RowU<7> t{};
            for(int j=0;j<14;j++)assert(!X.G.A[i][j]);
            for(int j=0;j<7;j++)t[j]=X.G.A[i][20-j];
            G.add(t);
        }
        G.reduce();
    }
    void rec(int h=6,int mask=0){
        ++tries;assert(tries<5000000);
        if(h<0){
            if(!X.check(0))return;
            ++count;
            int s=PS::size(mask),u=Survey::mask(X.X);
            int x=X.X[14];
            assert(x==16||x==32);
            if(x==32||s>=4||(s==2&&!(u&4)))return;
            // For the possible real contact, C d' is integral.
            for(int k=0;k<8;k++){
                Z z{};
                for(int g=0;g<8;g++)
                    z=z+X.column[0][g^k]*X.S.S.q0[g]*U(8*(g==0||g==2)-2);
                assert(z.div(64));
            }
            return;
        }
        auto& r=G.A[h];U u=0;
        for(int j=h+1;j<7;j++)u-=r[j]*X.X[20-j];
        if(u&(r[h]-1))return;
        int step=m/r[h],z=(u&(m-1))/r[h];
        if(h!=6&&!z){X.X[20-h]=0;rec(h-1,mask);}
        int b=mask|(1<<(6-h)),s=PS::size(b);
        bool plus=PS::size(mask)<s;
        if(plus)for(int j=h+1;j<7;j++){
            int v=X.X[20-j];if(s*v*v>X.cap[20-j])return;
        }
        int hi=isqrt(X.cap[20-h]/s),lo=plus||h==6?1:-hi;
        for(int v=lo+rem2(z-lo,step);v<=hi;v+=step)if(v){
            X.X[20-h]=v;rec(h-1,b);
        }
    }
};

// Test the first of the two induction columns in the span check
// of the preceding angular argument.
void span(Stable& H,const Basis& B){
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
        F d=residue((2+16*(g==0||g==2))*ic+(2*sign(4,g))*one,64);
        for(int j=0;j<8;j++)r[8*g+j]=d[j];
    }
    assert(!G.add(r));
}

struct Work {
    Lists lists;
    contact120::Survey survey;
    contact120::ExtraBounds tags;
    ll total=0,rows=0,filtered=0,ct=0,cr=0,joins=0;
    ll before[3]{},after[3]{},counts[16]{};
    int maxrows=0,maxwalk=0,maxct=0;
    set<Basis> orders;

    void check(const Basis& B,const Spec& a,Vac& V,
               const vector<Class>& opts,pair120::Work& P){
        ++total;orders.insert(B);
        assert(profile(a)==angle120::supported);
        auto& g=tags.tests.at(profile(a));
        assert(!g[0]&&g[3]>=601790&&g[6]>=762410);
        Stable H(a,0,V);Space S(4,H);assert(S.lambda()&&S.gamma());
        Restrict R(H,B);assert(!R.fail&&P.signs.bits(R.A)==32);

        angle120::unit_tests(lists,R.A,opts);
        for(auto& t:Lists::base(R.A,opts)){
            assert(t.code==162&&t.at5);
            assert(rem2(radical(t.z)[2],32)==16);
        }
        for(int m:{18,50,90,150})for(auto& t:lists.labels(R.A,1,m)){
            assert(t.sg>1&&t.sg<256&&(t.sg&m));
            if(m!=90&&t.sg==2)assert(!(radical(t.z)[2]%16));
            if(m==90&&t.at5)assert(t.sg==2||t.sg==8);
        }
        auto W=six120::orbit_order(B);for(auto& x:W)x=4*x;
        Lattice U(16);
        for(auto& x:six120::kernel(W,255))U.add(x);
        int weak=P.signs.bits(U);
        assert(contact120::Primitive(S,B,2,5).den<=2);

        RowSpace X(a,S,B);All A(X);A.rec();
        assert(A.calls<A.stop&&int(X.out.size())<A.limit);
        assert((A.first==vector<int>{2,5,0})&&A.val==12);
        assert(abs(X.x[1])==8&&(!X.x[3]||abs(X.x[3])==16));
        assert(!X.x[4]||abs(X.x[4])==16);
        assert(!X.x[0]&&!X.x[2]&&!X.x[5]&&(!X.y[0]||abs(X.y[0])==8));
        for(int i=1;i<6;i++)assert(!X.y[i]);
        maxrows=max(maxrows,A.calls);rows+=X.out.size();
        X.out.erase(remove_if(X.out.begin(),X.out.end(),[&](const auto& r){
            if(!row_test(X,r))return true;
            assert(!(r[0]%32));return false;
        }),X.out.end());
        filtered+=X.out.size();
        Search J(X,A);
        assert(J.masks[0]==5&&J.masks[2]==3&&J.masks[5]==3);
        PS Old(a,4,0,S,B);
        Probe M(Old,2,5,P.angles.covers(a,32));
        M.pool.resize(J.pool.size());J.M=&M;
        for(int k=0;k<int(J.pool.size());k++){
            auto& r=J.pool[k].r;
            if(r[2]||r[5]){
                auto& x=M.pool[k];x.r=r;M.init(x);
            }
        }
        Gate G(survey,P.angles,R.A,a,opts,2,5,false);
        Extra E(X,B);J.E=&E;J.G=&G;J.weak=weak;J.solve(E);
        maxwalk=max(maxwalk,J.calls);joins+=J.joins;
        for(int h=0;h<3;h++){before[h]+=J.before[h];after[h]+=J.after[h];}
        for(int h=0;h<16;h++)counts[h]+=J.counts[h];
        if(J.pure||J.mixed){
            ++ct;span(H,B);
            Contact C(X);C.rec();maxct=max(maxct,C.tries);cr+=C.count;
        }
    }
    void report()const{
        cout<<"Final assignments "<<total<<" orders "<<orders.size()
            <<" rows "<<rows<<" filtered "<<filtered<<endl;
        for(int i=0;i<3;i++)
            cout<<"Final stage "<<i+1<<" "<<before[i]<<" "<<after[i]<<endl;
        cout<<"Final joins "<<joins<<" shapes";
        for(auto n:counts)cout<<" "<<n;
        cout<<endl<<"Final contact "<<ct<<" "<<cr<<" work "<<maxrows
            <<" "<<maxwalk<<" "<<maxct<<endl;
    }
};
}
#ifndef OCTMULTIFIVEEND_INCLUDE
int main(){
    using namespace fivecase;
    prepare();six120::C.init();next120::cuts("octmultinext.txt");
    Coarse c(4,0);Filter F;
    plus120::Work W;pair120::Work P;contact120::Work T;
    oddpair120::Work U;phase120::Work Z;block120::Work M;angle120::Work A;norm120::Work N;triple120::Work D;seven120::Work G;equal120::Work E;end120::Work J;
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
               G.keep(B,L,a,F.V,opts,P)&&E.keep(B,L,a,F.V,opts,P))
                J.check(B,a,F.V,opts,P);
        }
    }
    c.report();F.report();fiveunits::Trace().check(F.single);
    W.report();P.report();T.report();U.report();Z.report();M.report();A.report();N.report();D.report();G.report();E.report();J.report();
}
#endif
