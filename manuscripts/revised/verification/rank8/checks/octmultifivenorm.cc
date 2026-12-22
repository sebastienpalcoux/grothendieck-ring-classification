// Mixed global and local moments on complete eighth-rotation columns.
// Compile under C++17 with assertions enabled.
#define OCTMULTIFIVEANGULAR_INCLUDE
#include "octmultifiveangular.cc"
namespace norm120 {
using namespace angle120;
using angle120::Class;
using angle120::Profile;
using oddpair120::List;

constexpr Profile types[]={
 {224,256,0,192,64,128,128,256,0,128,128,256,0,-128,192,0,-96},
 {224,128,128,256,0,128,128,256,0,256,0,128,128,-128,192,0,-32},
 {224,256,0,128,128,128,128,256,0,256,0,128,128,-128,192,0,-96}
};

// Two radical residues, the contact code, and either a sign mask
// (off induction) or the flag for the fifth-prime test (on induction).
using Link=array<int,4>;
using Four=array<F,4>;                     // sum, square, weighted sum and square
using Pair=array<F,2>;
using Body=map<Four,set<Link>>;
using Stamp=array<int,4>;
using Table=vector<pair<Four,Link>>;

Link link(F z,int j,int code){
    auto a=radical(z);
    return {rem2(a[4],16),rem2(a[2+j],16),code,0};
}
Link scale(Link v,int u){
    for(int k=0;k<2;k++)v[k]=rem2(v[k]*u,16);
    return v;
}
bool joints(Link b,Link x,Link y){
    if(b[2]!=x[2]&&b[2]!=y[2])return false;
    for(int r=1;r<16;r+=2)for(int s=1;s<16;s+=2)
        if(!(rem2(b[0]-r*x[0]-s*y[0],16))&&
           !(rem2(b[1]-r*x[1]-s*y[1],16)))return true;
    return false;
}
F square(F v){return times2(v,v,64);}
Four minus4(const Four& x,const Four& y){
    Four a{};for(int k=0;k<4;k++)a[k]=residue(x[k]-y[k],32);
    return a;
}
using Sums=set<pair<Pair,Link>>;

// The odd scalar on beta is normalized to one.
struct Targets {
    Table data;
    int j;
    vector<int> H;
    Targets(Space& S,int j,const List& list):j(j){
        array<F,8> den{};
        for(int g=0;g<8;g++)if(sign(2^label[j],g)>0){
            H.push_back(g);
            den[g]=residue(Space::cv(S.S.P[0].p[g].divide(12).inv()),32);
        }
        set<pair<Four,Link>> all;
        for(auto& x:list){
            Four a{};
            for(int g:H){
                F f=times2(act(g,x.z),den[g],32),t=square(f);
                a[0]=a[0]-(2+16*(g==0))*f;
                a[1]=a[1]+(8*(g==0)-1)*t;
                a[2]=a[2]+(2-8*(g==0))*f;
                a[3]=a[3]+(1-4*(g==0))*t;
            }
            for(auto& y:a)y=residue(y,32);
            auto l=link(x.z,j,x.code);l[3]=x.at5;all.emplace(a,l);
        }
        data.assign(all.begin(),all.end());
        assert(!data.empty());
    }
    Sums target()const{
        Sums a;
        for(auto& [u,x]:data){
            Pair b={u[0],u[1]};
            Link t=x;t[3]=0;
            a.emplace(b,t);
        }
        return a;
    }
};

struct Mixed {
    using K8=tuple<Basis,int,Four>;
    map<K8,Sums> regular;
    map<tuple<Basis,int>,Sums> single4;
    map<tuple<Basis,int,Table,F,F>,bool> memo;
    Lists L;
    // The two positions of a four-orbit on the chosen half use g=0,2.
    // Their f-values are z,w here. The input radicals are stored in l.
    struct Row {
        F z,w,r,t;
        Link l;
        Four stamp(int a,int b)const{
            return {residue(2*(z+w),32),residue(r+t,32),
                    residue(2*(a*z+b*w),32),residue(a*r+b*t,32)};
        }
    };
    static int mask(int j){return j==4?60:150;}
    static vector<Stamp> coefficients(){
        vector<Stamp> v;
        for(int a=-3;a<=3;a++)for(int b=a;b<=3;b++)
            for(int c=a;c<=3;c++){
                int d=-a-b-c;
                if(d<c||a*a+b*b+c*c+d*d>12)continue;
                v.push_back({a,b,c,d});
            }
        assert(v.size()==18);return v;
    }
    // Use one weighted sum and its adjacent congruence.
    bool split(const Lattice& A,const Targets& T,F c,F d){
        auto key=make_tuple(A.a,T.j,T.data,c,d);
        auto it=memo.find(key);if(it!=memo.end())return it->second;
        bool& yes=memo[key];
        auto& labels=L.labels(A,1,mask(T.j));
        vector<Row> rows[2];
        for(int v=0;v<2;v++)for(auto& x:labels)for(int t=1;t<16;t+=2){
            F z=residue(t*x.z,16),w=act(2,z),q=v?d:c;
            F f=times2(z,q,16),g=times2(w,q,16);
            rows[v].push_back({f,g,square(f),square(g),link(z,T.j,x.code)});
        }
        for(auto [a,b,c0,d0]:coefficients())for(int v=0;v<1+(c!=d);v++){
            Body Y;
            for(auto& w:rows[1-v])Y[w.stamp(c0,d0)].insert(w.l);
            for(auto& t:rows[v]){
                auto s=t.stamp(a,b);
                for(auto& [k,u]:T.data){
                    auto it=Y.find(minus4(k,s));if(it==Y.end())continue;
                    for(auto& y:it->second)if(joints(u,t.l,y))return yes=true;
                }
            }
        }
        return false;
    }
    // Two separated orbits on the first column. The sign and norm
    // tests are applied only after matching the unweighted sums.
    bool separate(const Lattice& A,const Targets& T,bool tiny){
        auto key=make_tuple(A.a,T.j);
        if(!single4.count(key)){
            auto& R=single4[key];
            for(auto& x:L.labels(A,1,mask(T.j)))for(int d=1;d<16;d+=2){
                F z=residue(d*x.z,16),s{},v{};
                for(int g=0;g<4;g++){
                    auto f=act(g,z);
                    s=s+f;v=v+square(f);
                }
                Link l=link(z,T.j,x.code);l[1]=0;l[3]=x.sg;
                R.emplace(Pair{residue(s,32),residue(v,64)},l);
            }
        }
        auto& R=single4[key];
        for(auto& [b,u]:T.data)for(auto& [r,x]:R)for(auto& [s,y]:R){
            if(residue(b[0]-r[0]-s[0],32)!=F{}||residue(2*b[1]-r[1]-s[1],64)!=F{})continue;
            if(u[2]!=x[2]&&u[2]!=y[2])continue;
            if(rem2(u[0]-x[0]-y[0],16))continue;
            if(!x[3]||!y[3]||x[3]==1||y[3]==1)return true;
            if((x[3]==4)!=(y[3]==4))continue;  // indicator balance
            if(tiny&&u[3])continue;           // the norm at five
            if(!tiny&&x[3]==32&&y[3]==32)continue; // the sign at index 5
            return true;
        }
        return false;
    }
    // A single orbit of eight, including the possible union of two
    // equal signed row orbits. Use only the two unweighted sums.
    bool transitive(const Lattice& A,const Targets& T,RowSpace& X,PS::Col row){
        assert(row[2]==32&&row[T.j]==32);
        X.X=row;
        auto c=X.eval(0);
        Four den{};
        int k=0;
        for(int g:T.H)den[k++]=residue(Space::cv(c[g].divide(1).inv()),16);
        auto key=K8{A.a,T.j,den};
        if(!regular.count(key)){
            auto& R=regular[key];
            for(auto& x:L.labels(A,1,254)){
                if(T.j==4&&x.sg==2)continue; // the sign at index 1
                Link l=scale(link(x.z,T.j,x.code),2);
                F s{},v{};
                int h=0;
                for(int g:T.H){
                    F f=times2(act(g,x.z),den[h++],16);
                    s=s+f;v=v+square(f);
                }
                for(int t=1;t<16;t+=2){
                    Pair sig={residue(2*t*s,32),residue((t*t)*v,32)};
                    R.emplace(sig,scale(l,t));
                }
            }
        }
        for(auto& b:T.target())if(regular[key].count(b))return true;
        return false;
    }
};
struct Search:angle120::Joint{
    using angle120::Joint::Joint;
    Mixed* filter=nullptr;
    Targets* target=nullptr;
    const Lattice* order=nullptr;
    oddpair120::Projection* firstTest=nullptr;
    bool only5=false;
    bool pass=false;
    int count[4]{};
    bool initial(){
        if(ids.empty()||ids.size()>2)return true;
        auto& x=pool[ids.front()];auto& y=pool[ids.back()];
        if(x.v%4||y.v%4||x.v>8||y.v>8)return true;
        if(ids.size()==1){
            if(x.s!=2&&x.s!=8)return true;
            assert(abs(x.r[2])==(x.s==2?64:32));
            return firstTest->possible({x.s,x.v/4,Survey::mask(x.r)});
        }
        if(x.s!=4||y.s!=4||abs(x.r[2])!=32||abs(y.r[2])!=32)return true;
        if(Gate::match(x.r,y.r)&&firstTest->possible({8,x.v/4,254}))return true;
        return firstTest->possible({4,x.v/4,Survey::mask(x.r),y.v/4,Survey::mask(y.r)});
    }
    // An unexpected shape is always retained.
    bool retained(){
        int j=v[1];vector<int> pos;
        for(int k:ids)if(pool[k].r[2])pos.push_back(k);
        if(pos.size()>2||pos.empty())return true;
        auto& e=pool[pos.front()];auto& f=pool[pos.back()];
        if(e.v!=4||f.v!=4||e.r[2]!=32||f.r[2]!=32||e.r[j]!=f.r[j]||
           (e.r[j]!=0&&e.r[j]!=32))return true;
        bool single=!e.r[j];
        if(pos.size()==2){
            if(e.s!=4||f.s!=4||Survey::mask(e.r)!=Mixed::mask(j)||Survey::mask(f.r)!=Mixed::mask(j))return true;
            Four den{};int ii=0;
            for(auto k:pos){
                auto& r=pool[k].r;
                for(int h=15;h<20;h++)if(r[h])return true;
                if(abs(r[20])%8!=4)return true;
                X.X=r;auto c=X.eval(0);
                assert((c[0]-c[2]).div(64));
                auto z=residue(Space::cv(c[0].divide(1).inv()),16);
                if(!r[14])z=one;
                den[ii++]=z;
            }

            if(single){
                if(j!=4||e.r[14]||f.r[14]||abs(e.r[20])!=4||abs(f.r[20])!=4||Gate::match(e.r,f.r))return true;
                bool tiny=false;
                for(int k:ids)if(pool[k].r[j]){
                   auto& z=pool[k];
                   if(z.s==2&&z.v==4&&Survey::mask(z.r)==24&&abs(z.r[j])==64){tiny=true;continue;}
                   if(z.v||abs(z.r[j])!=32||!only5)return true;
                }
                count[tiny?2:3]++;
                return filter->separate(*order,*target,tiny);
            }
            count[0]++;
            if(filter->split(*order,*target,den[0],den[1]))return true;
            if(!Gate::match(e.r,f.r))return false;
        }else if(e.s!=8||single)return true;
        count[1]++;
        return filter->transitive(*order,*target,X,e.r);
    }
    void run(int d,int start,const block120::Gram& remain){
        if(pass||++calls>=limit)return;
        if(d==2){pass=retained();return;}
        int i=first[d];
        if(!remain[i][2]){
            if(!test(i))return;
            if(i==2&&!initial())return;
            if(i==v.back()&&!complete())return;
            run(d+1,start,remain);return;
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
            ids.push_back(k);run(d,k,r);ids.pop_back();
            if(calls>=limit||pass)return;
        }
    }
};
struct Work {
    Mixed mix;
    Survey survey;
    contact120::ExtraBounds tags;
    ll total=0,seen=0,rows=0,retained=0,pattern[3][4]{};
    int maxrows=0,maxwalk=0;
    set<Profile> pending;
    set<Basis> orders;
    bool exclude(const Basis& B,const Spec& a,Vac& V,
                 const vector<Class>& opts,pair120::Work& P){
        ++total;
        auto p=profile(a);
        int h=0;while(h<3&&types[h]!=p)h++;
        if(h>=3)return false;
        ++seen;
        Stable H(a,0,V);Space S(4,H);assert(S.lambda()&&S.gamma());
        Restrict R(H,B);assert(!R.fail);
        RowSpace X(a,S,B);All A(X);A.rec();
        assert(A.calls<A.stop&&int(X.out.size())<A.limit);
        assert(A.active.size()==2&&A.active[0]==2);
        int j=A.active[1];
        assert(j==4||j==5);
        maxrows=max(maxrows,A.calls);
        rows+=X.out.size();
        int mask=P.signs.bits(R.A);
        if(!mask)X.out.erase(remove_if(X.out.begin(),X.out.end(),[&](const auto& r){X.X=r;return !PS::sval(X.eval(0)[0]);}),X.out.end());
        Search J(X,A);J.only5=mask==32;
        assert(J.masks[2]==3&&J.masks[j]==3);
        assert(tags.tests[p][0]);
        PS Old(a,4,0,S,B);
        Probe M(Old,2,j,P.angles.covers(a,mask));
        M.pool.resize(J.pool.size());J.M=&M;
        for(int k=0;k<int(J.pool.size());k++){
            auto& r=J.pool[k].r;
            if(r[2]||r[j]){
                auto& x=M.pool[k];x.r=r;M.init(x);
            }
        }
        Gate U(survey,P.angles,R.A,a,opts,2,j,true);J.G=&U;
        set<oddpair120::Unit> units;
        for(auto& [m,z]:opts)if(R.A.contains(z))Lists::add(units,z,m,0);
        List b(units.begin(),units.end());
        oddpair120::Projection Y(mix.L,R.A,a,P.angles,b);
        Targets T(S,j,b);
        J.order=&R.A;J.target=&T;J.filter=&mix;J.firstTest=&Y;
        J.run(0,0,X.goal);
        assert(J.calls<J.limit);
        maxwalk=max(maxwalk,J.calls);
        for(int i=0;i<4;i++)pattern[h][i]+=J.count[i];
        return !J.pass;
    }
    bool keep(const Basis& B,Odd&,const Spec& a,Vac& V,const vector<Class>& opts,pair120::Work& P){
        if(exclude(B,a,V,opts,P))return false;
        ++retained;orders.insert(B);pending.insert(profile(a));return true;
    }
    void report()const {
        cout<<"Mixed profiles "<<total<<" tested "<<seen<<" rows "<<rows<<endl;
        for(int h=0;h<3;h++){
            cout<<"Mixed orbit tests "<<h+1;
            for(ll x:pattern[h])cout<<" "<<x;
            cout<<endl;
        }
        cout<<"Mixed work "<<maxrows<<" "<<maxwalk<<endl;
        cout<<"Mixed survivors "<<retained<<" profiles "<<pending.size()<<" orders "<<orders.size()<<endl;
    }
};
}
#ifndef OCTMULTIFIVENORM_INCLUDE
int main(){
    using namespace fivecase;
    prepare();six120::C.init();next120::cuts("octmultinext.txt");
    Coarse c(4,0);Filter F;
    plus120::Work W;pair120::Work P;contact120::Work T;
    oddpair120::Work U;phase120::Work Z;block120::Work M;angle120::Work A;norm120::Work N;
    for(auto& B:c.O){
        auto z=c.search(B);if(z.empty())continue;
        Odd L(4,0,B);
        for(auto& a:z){
            auto opts=F.pass(L,a);if(opts.empty())continue;
            F.orders.insert(B);
            if(!W.exclude(B,L,a,F.V)&&P.keep(B,a,F.V,opts)&&
               T.keep(B,L,a,F.V,opts,P)&&U.keep(B,L,a,F.V,opts,P)&&
               Z.keep(B,L,a,F.V,opts,P)&&M.keep(B,L,a,F.V,opts,P)&&A.keep(B,L,a,F.V,opts,P))
                N.keep(B,L,a,F.V,opts,P);
        }
    }
    c.report();F.report();fiveunits::Trace().check(F.single);
    W.report();P.report();T.report();U.report();Z.report();M.report();A.report();N.report();
}
#endif
