// Primitive saturation at 8,24 followed by two projected moment tests.
// C++17, assertions enabled. Verify octmultifiveodd.txt separately.
#define OCTMULTIFIVECONTACT_INCLUDE
#include "octmultifivecontact.cc"
namespace oddpair120 {
using namespace contact120;
using pair120::Class;
using pair120::Profile;
using pair120::Probe;
constexpr int first=2,second=4;  // indices of 8 and 24 in the spectral lists

struct Bounds {
    map<Profile,array<int,2>> lower;
    Bounds(){
        ifstream f("octmultifiveodd.txt");assert(f);
        string line;
        while(getline(f,line)){
            istringstream r(line);int d,n;Profile p{};
            assert(r>>d>>n);assert(d==8||d==24);
            for(int& x:p)assert(r>>x);
            lower[p][d==24]=n;
        }
        assert(lower.size()==2);
    }
    bool applies(const Profile& p) const {
        auto it=lower.find(p);
        return it!=lower.end()&&it->second[0]>=964530&&it->second[1]>=938790;
    }
};

// Repeat the primitive test of octmultifivecontact.cc, allowing squared
// norm two. Only the bound on each absolute entry will be needed.
void primitive_bound(Space& S,const Basis& B){
    int c=1;while(rem2(1+15ll*c*c,4096))c+=4;
    F r=(3*c)*(2*phi-one);
    vector<F> tests;
    for(auto y:B)for(int l=0;l<6;l++){
        auto a=radical(y);
        tests.push_back({a[4],a[6],32<<l});
        y=times2(y,y,2048);
    }
    auto possible=[&](int a,int b){
        if((a+b)%2)return false;
        for(auto t:tests)for(int s:{1,-1}){
            F v=(a*rem2(t[0],t[2]))*one+(s*b*rem2(t[1],t[2]))*residue(r,t[2]);
            if(residue(v,t[2])!=F{})return false;
        }
        Mat f{};
        for(int g=0;g<8;g++){
            int u=a*sign(2,g),v=-b*sign(3,g);
            f[g]=(root[1]*U((u+v)/2)+root[3]*U((v-u)/2))*S.S.q0[g];
        }
        return S.test(f)&&!S.S.apply(f,true);
    };
    int j=1+2*abs(S.S.a[off+Y12+second])/D;
    for(int a=0;a<=11;a++)for(int b=0;b<=11;b++)if(a%4||b%4){
        int s=a&&b?2:1;
        if(s*a*a<=128&&s*b*b<=64*j)assert(!possible(a,b));
    }
}

// Projective unit lists, with the two odd-prime tests retained together.
struct Unit {
    F z;int code,sg,at5;
    bool operator<(const Unit& b)const{
        return tie(z,code,sg,at5)<tie(b.z,b.code,b.sg,b.at5);
    }
};
using List=vector<Unit>;
struct Lists {
    using Key=tuple<Basis,int,int>;
    map<Key,List> cache;
    static bool at_five(F b,int m){
        if(m&2)return false;
        auto a=radical(b);int mask=0;
        for(int h=0;h<8;h++)if(a[h]%5)mask|=1<<eta[h];
        return mask==8; // just the binary character 3, of conductor 24
    }
    static void add(set<Unit>& out,F z,int m,int sg){
        using namespace six120;
        auto& t=C.masks[m];
        auto it=C.H.find(pack4(normal(mul(residue(z,16),t.inv,16),16)));
        if(it==C.H.end())return;
        F u=normal(residue(z,16),16);
        for(auto& [a,b]:it->second){
            F w=mododd(prod(a,t.a),3);
            if(sg&&!(m&1)&&tr(w)%3)continue;
            out.insert({u,code3(w,m),sg,at_five(mododd(prod(b,t.b),5),m)});
        }
    }
    static List base(const Lattice& A,const vector<Class>& opts){
        set<Unit> out;
        for(auto& [m,z]:opts)if(A.contains(z))add(out,z,m,0);
        assert(!out.empty());
        for(auto& x:out)assert(x.at5);
        return List(out.begin(),out.end());
    }
    const List& labels(const Lattice& A,int n,int mask){
        Key key{A.a,n,mask};auto it=cache.find(key);if(it!=cache.end())return it->second;
        assert(n>=0&&n<=2&&six120::bits(mask)>=2);
        Lattice H(64);
        for(auto& x:Restrict::dual(A))H.add((4<<n)*x);
        six120::Slice S(six120::kernel(H.a,mask),0);
        set<Unit> out;
        S.each([&](F z){
            using namespace six120;
            for(int m:C.coarse[pack3(z)]){
                int s=C.masks[m].sig;if(!s||s==255)continue;
                int k=sign_mask(s);if(k==1||(k&mask))add(out,z,m,k);
            }
            return false;
        });
        return cache.emplace(key,List(out.begin(),out.end())).first->second;
    }
};

// Squaring the column e_0+e_1 separates the first support.
struct Projection {
    using Stamp=array<int,10>; // seven traces, J_8 up to odd scaling, three, sign
    using Key=array<int,3>; // orbit length (0 on induction), valuation, mask
    using Pair=array<int,5>;
    map<Key,vector<Stamp>> cache;
    map<Pair,bool> applied;
    Lists& L;const Lattice& A;const Spec& a;Angles& angles;const List& base;
    Projection(Lists& L,const Lattice& A,const Spec& a,Angles& angles,const List& base):
         L(L),A(A),a(a),angles(angles),base(base){}
    const vector<Stamp>& stamps(int s,int n,int mask){
        Key key{s,n,mask};auto it=cache.find(key);if(it!=cache.end())return it->second;
        const auto& v=s?L.labels(A,n,mask):base;
        set<Stamp> out;
        for(auto& t:v){
            F z=t.z,iz=power(z,95,16);Stamp b{};bool ok=true;
            for(int h=1;h<=7;h++){
                F x=times2(act(h,z),iz,16);
                if(s)b[h-1]=rem2((s==2?4:s/2)*tr(x),16);
                else{
                    F u=residue(8*(x+act(1,x))-4*tr(x)*one,16);
                    for(int k=1;k<8;k++)if(u[k])ok=false;
                    b[h-1]=u[0];
                }
            }
            b[7]=gcd(16,radical(z)[4]);b[8]=t.code;b[9]=t.sg;
            if(ok)out.insert(b);
        }
        return cache.emplace(key,vector<Stamp>(out.begin(),out.end())).first->second;
    }
    bool possible(Pair key){
        auto it=applied.find(key);if(it!=applied.end())return it->second;
        return applied.emplace(key,check(key)).first->second;
    }
    bool check(Pair key){
        auto [s,n,r,m,t]=key;
        bool two=s==4;
        const auto& B=stamps(0,0,0);
        const auto& X=stamps(s,n,r);
        Stamp zero{};
        const vector<Stamp> no_second{zero};
        const auto& Y=two?stamps(4,m,t):no_second;
        int c=(s==8?8:4)<<n,d=two?4<<m:8;
        for(auto& b:B)for(auto& x:X)for(auto& y:Y){
            if(x[8]!=b[8]&&(!two||y[8]!=b[8]))continue;
            int p=b[7]*8,u=c*x[7],v=two?d*y[7]:128;
            int q=min({p,u,v});
            if(q<16*min({8,c,d})&&((p==q)+(u==q)+(v==q))%2)continue;
            bool ok=true;
            for(int h=0;h<7;h++)if((b[h]-x[h]-y[h])%16)ok=false;
            if(ok&&!(angles.covers(a,x[9]|y[9])&2))return true;
        }
        return false;
    }
    bool excludes(const Probe& Q){
        if(Q.ids.size()>2)return false;
        auto& x=Q.pool[Q.ids.front()];auto& y=Q.pool[Q.ids.back()];
        if(x.v%4||y.v%4||x.v>8||y.v>8)return false;
        if(Q.ids.size()==1){
            if(x.s!=2&&x.s!=8)return false;
            assert(abs(x.r[first])==(x.s==2?64:32));
            return !possible({x.s,x.v/4,Survey::mask(x.r)});
        }
        if(x.s!=4||y.s!=4||abs(x.r[first])!=32||abs(y.r[first])!=32)return false;
        if(Gate::match(x.r,y.r)&&possible({8,x.v/4,254}))return false;
        return !possible({4,x.v/4,Survey::mask(x.r),y.v/4,Survey::mask(y.r)});
    }
};

// Common supports. Apply the simultaneous tests of the contact stage,
// keeping also the requirement that at least one orbit can meet at five.
struct Common {
    using Link=array<int,5>;
    using Stamp=Survey::Stamp;
    using Body=map<Stamp,set<Link>>;
    using Key=array<int,3>;
    using Pair=array<int,5>;
    map<Key,Body> cache;
    map<Pair,bool> applied;
    Projection& P;Survey::Maker M{first,second};
    explicit Common(Projection& P):P(P){}
    const Body& list(int cat,int n,int mask){
        Key key{cat,n,mask};auto it=cache.find(key);if(it!=cache.end())return it->second;
        const auto& units=cat?P.L.labels(P.A,n,mask):P.base;
        auto& a=cache[key];
        for(auto& u:units){
            auto& w=a[M.stamp(u.z,cat,mask)];
            F j=radical(u.z);
            for(int r=1;r<16;r+=2)w.insert({rem2(r*j[4],16),rem2(r*j[6],16),u.code,u.sg,u.at5});
        }
        return a;
    }
    bool possible(Pair key){
        auto it=applied.find(key);if(it!=applied.end())return it->second;
        return applied.emplace(key,check(key)).first->second;
    }
    bool check(Pair key){
        auto [s,n,r,m,t]=key;
        const auto& B=list(0,0,0);
        const auto& X=list(s,n,r);
        if(s==8){
            for(auto& [w,D]:B){
                auto it=X.find(w);if(it==X.end())continue;
                for(auto& b:D)for(auto& x:it->second){
                    if(x[2]!=b[2]||!x[4])continue;
                    if((b[0]-(x[0]<<n))%16||(b[1]-(x[1]<<n))%16)continue;
                    if(!P.angles.covers(P.a,x[3]))return true;
                }
            }
        }else{
            const auto& Y=list(4,m,t);
            for(auto& [w,D]:B)for(auto& [v,U]:X){
                Stamp p{};for(int h=0;h<7;h++)p[h]=residue(w[h]-v[h],16);
                auto it=Y.find(p);if(it==Y.end())continue;
                for(auto& b:D)for(auto& x:U)for(auto& y:it->second){
                    if((x[2]!=b[2]&&y[2]!=b[2])||(!x[4]&&!y[4]))continue;
                    int q=n&&m?32:16;
                    if(((x[0]<<n)+(y[0]<<m)-2*b[0])%q||((x[1]<<n)+(y[1]<<m)-2*b[1])%q)continue;
                    if(!P.angles.covers(P.a,x[3]|y[3]))return true;
                }
            }
        }
        return false;
    }
    bool excludes(const Probe& Q){
        if(Q.ids.size()>2)return false;
        for(int k:Q.ids){
            auto& x=Q.pool[k];
            if(x.v%4||x.v>8||abs(x.r[first])!=32||abs(x.r[second])!=32)return false;
        }
        auto& x=Q.pool[Q.ids.front()];auto& y=Q.pool[Q.ids.back()];
        if(Q.ids.size()==1){assert(x.s==8);return !possible({8,x.v/4,254});}
        if(x.s!=4||y.s!=4)return false;
        if(Gate::match(x.r,y.r)&&possible({8,x.v/4,254}))return false;
        return !possible({4,x.v/4,Survey::mask(x.r),y.v/4,Survey::mask(y.r)});
    }
};

// Mixed ratio h(p_Y)/c_Y on the separated first support.
struct Lift {
    using Row=array<int,7>;
    using Key=pair<int,Row>;
    using Coeff=array<F,4>;
    struct Data {
        int j,sg,code;Coeff v;
        bool operator<(const Data& y)const{return tie(j,sg,code,v)<tie(y.j,y.sg,y.code,y.v);}
    };
    map<Key,set<Data>> cache;
    map<tuple<Row,Row,bool>,bool> applied;
    Projection& P;PS& X;
    Lift(Projection& P,PS& X):P(P),X(X){}
    static Row row(const Probe::Orbit& x){
        Row r{};for(int k=0;k<7;k++)r[k]=x.r[14+k]*signum(x.r[first]);return r;
    }
    const set<Data>& list(int s,Row r){
        Key key{s,r};auto it=cache.find(key);if(it!=cache.end())return it->second;
        const auto& v=s?P.L.labels(P.A,1,s==4?60:254):P.base;
        Mat c{};
        if(s){
            X.X={};copy(r.begin(),r.end(),X.X.begin()+14);
            c=X.eval(0);for(auto& z:c)z=z.divide(1);
            for(int g=0;g<4;g++)assert((c[g]+c[4+g]).div(16));
        }else for(int g=0;g<8;g++)c[g]=X.S.S.P[0].p[g].divide(12);
        array<F,8> u{};
        for(int g=0;g<8;g++)u[g]=residue(Space::cv(c[g].inv()),16);
        auto& E=cache[key];
        for(auto& w:v){
            if(s&&residue(w.z+act(4,w.z),8)!=F{})continue;
            Data e{rem2(radical(w.z)[4],16),w.sg,w.code,{}};
            for(int h=0;h<4;h++){
                F a{};
                if(s){for(int g=0;g<s;g++)a=a+prod(act(g^h,w.z),u[g]);}
                else{for(int g=0;g<8;g+=2)a=a-2*prod(act(g^h,w.z),u[g]);}
                e.v[h]=residue(a,16);
            }
            E.insert(e);
        }
        return E;
    }
    bool check(Row x,Row y,bool repeat){
        const auto& B=list(0,{});
        if(repeat){
            const auto& W=list(8,x);
            for(auto& b:B)for(auto& z:W){
                if(z.code!=b.code||(P.angles.covers(P.a,z.sg)&2))continue;
                for(int t=1;t<16;t+=2){
                    if((2*t*z.j-b.j)%16)continue;
                    bool ok=true;
                    for(int h=0;h<4;h++)if(residue(b.v[h]-t*z.v[h],16)!=F{})ok=false;
                    if(ok)return true;
                }
            }
        }
        const auto& U=list(4,x);const auto& W=list(4,y);
        for(auto& b:B)for(auto& z:U)for(auto& w:W){
            if((z.code!=b.code&&w.code!=b.code)||(P.angles.covers(P.a,z.sg|w.sg)&2))continue;
            for(int t=1;t<16;t+=2)for(int r=1;r<16;r+=2){
                if((t*z.j+r*w.j-b.j)%16)continue;
                bool ok=true;
                for(int h=0;h<4;h++)if(residue(b.v[h]-t*z.v[h]-r*w.v[h],16)!=F{})ok=false;
                if(ok)return true;
            }
        }
        return false;
    }
    bool excludes(const Probe& Q){
        if(Q.ids.size()!=2)return false;
        for(int k:Q.ids){
            auto& x=Q.pool[k];
            if(x.s!=4||x.v!=4||Survey::mask(x.r)!=60||abs(x.r[first])!=32||x.r[second])return false;
            for(int j=0;j<7;j++)if(j!=1&&j!=6&&x.r[14+j])return false;
        }
        auto& a=Q.pool[Q.ids.front()];auto& b=Q.pool[Q.ids.back()];
        Row x=row(a),y=row(b);bool repeat=Gate::match(a.r,b.r);
        auto key=make_tuple(x,y,repeat);
        auto it=applied.find(key);if(it==applied.end())it=applied.emplace(key,check(x,y,repeat)).first;
        return !it->second;
    }
};

struct Walker:Probe {
    Projection& R;
    Common M;
    Lift L;
    ll projected=0,common=0,separate=0;
    Walker(PS& P,int flags,Projection& R):Probe(P,first,second,flags),R(R),M(R),L(R,P){
        assert(h1==1);limit=18000000;
    }
    bool local(){
        for(int h:ids)fill(pool[h]);
        for(int t=0;t<3*ns;t+=3){
            Z a=base.sig[t]+base.sig[t+1],b=base.sig[t]-base.sig[t+2];
            for(int h:ids){
                auto& s=pool[h].sig;
                a=a+s[t]+s[t+1];b=b+s[t]-s[t+2];
            }
            if(!a.div(m)||!b.div(m))return false;
        }
        return true;
    }
    void search(int start,OrbitCost left,Probe::Bounds cap){
        if(++visited>limit)return;
        if(!left[0]){
            if(R.excludes(*this)){++projected;return;}
            if(!local())return;
            if(left[3]){
                if(L.excludes(*this)){++separate;return;}
                sol=1;return;
            }
            visit();if(!sol)return;
            if(M.excludes(*this)){++common;sol=0;}
            return;
        }
        for(int k=start;k<int(pool.size());k++){
            auto& x=pool[k];if(!x.cost[0])break;
            if(x.cost[0]>left[0]||x.cost[3]>left[3])continue;
            auto u=left;for(int i=0;i<6;i++)u[i]-=x.cost[i];
            if((!u[0]&&(u[1]||u[2]))||(!u[3]&&(u[4]||u[5])))continue;
            auto v=cap;bool ok=true;
            for(int i=0;i<28;i++)if((v[i]-=x.cap[i])<0){ok=false;break;}
            if(!ok)continue;
            ids.push_back(k);search(k,u,v);ids.pop_back();
            if(sol||visited>=limit)return;
        }
    }
};

struct Work {
    Bounds cuts;
    ExtraBounds contact;
    Lists L;
    ll count[8]{},totals[3]{};
    set<Basis> orders;set<Profile> profiles;
    bool exclude(const Basis& B,const Spec& a,Vac& V,const vector<Class>& opts,pair120::Work& P){
        count[0]++;
        auto p=profile(a);if(!cuts.applies(p))return false;
        count[1]++;assert(contact.tests[p][0]);
        assert(a[off+Y12+first]==-D/2);
        assert(!a[off+Y12+second]||2*abs(a[off+Y12+second])==D);
        Stable H(a,0,V);Space S(4,H);assert(S.lambda()&&S.gamma());
        primitive_bound(S,B);
        Restrict R(H,B);assert(!R.fail);
        auto U=Lists::base(R.A,opts);
        Projection Y(L,R.A,a,P.angles,U);
        PS X(a,4,0,S,B);int v=Active::val(X,first,second);
        Active A(X,first,second,1<<max(0,8-v/4));A.stop=2500000;A.rec(20,0);
        if(A.calls>=A.stop||int(X.out.size())>=A.limit){count[2]++;return false;}
        Walker Q(X,P.angles.covers(a,P.signs.bits(R.A)),Y);Q.search(0,Q.goal,Q.rem);
        if(Q.visited>=Q.limit){count[3]++;return false;}
        if(Q.sol){count[4]++;return false;}
        if(Q.separate)count[5]++;
        totals[0]+=Q.projected;totals[1]+=Q.common;totals[2]+=Q.separate;
        count[6]++;return true;
    }
    bool keep(const Basis& B,Odd&,const Spec& a,Vac& V,const vector<Class>& opts,pair120::Work& P){
        if(exclude(B,a,V,opts,P))return false;
        count[7]++;profiles.insert(profile(a));orders.insert(B);return true;
    }
    void report()const{
        cout<<"Projected support tests";for(ll n:count)cout<<" "<<n;
        cout<<" profiles "<<profiles.size()<<" orders "<<orders.size()<<endl;
        cout<<"Projected, common, separated";for(ll n:totals)cout<<" "<<n;cout<<endl;
    }
};
}
#ifndef OCTMULTIFIVEODD_INCLUDE
int main(){
    using namespace fivecase;
    prepare();six120::C.init();next120::cuts("octmultinext.txt");
    Coarse c(4,0);Filter F;
    plus120::Work W;pair120::Work P;contact120::Work T;oddpair120::Work U;
    for(auto& B:c.O){
        auto z=c.search(B);if(z.empty())continue;
        Odd L(4,0,B);
        for(auto& a:z){
            auto opts=F.pass(L,a);if(opts.empty())continue;
            F.orders.insert(B);
            if(!W.exclude(B,L,a,F.V)&&P.keep(B,a,F.V,opts)&&T.keep(B,L,a,F.V,opts,P))
                U.keep(B,L,a,F.V,opts,P);
        }
    }
    c.report();F.report();fiveunits::Trace().check(F.single);
    W.report();P.report();T.report();U.report();
}
#endif
