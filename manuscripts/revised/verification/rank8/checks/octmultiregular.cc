// Galois orbits on the common support at q=32, j=2.
// C++17 with assertions. Input is the j=2 projection of octmultisparse.cc.
#define OCTMULTIWAVEPEAK_INCLUDE
#include "octmultiwavepeak.cc"

namespace reg120 {
using namespace low120;
using namespace six120;
using Profile=array<int,17>;
using Coordinates=array<int,2>;
using Sums=array<F,14>;

F factor;
Basis ratio;
void setup(){
    factor=prod(rho,rho);
    for(int g=0;g<8;g++){
        auto u=half(prod(act(g,rho),invrho));
        ratio[g]=times2(u,u,16);
        assert(res(ratio[g])==1);
        auto t=radical(prod(factor,basis[g]));
        for(int i=0;i<8;i++)if(eta[i]&2)assert(t[i]%2==0);
    }
}
Coordinates coord(F v,int i,int j){
    auto t=radical(v);
    Coordinates a{};
    for(int h=0;h<8;h++){
        if(eta[h]==i)a[0]=rem2(t[h],32);
        if(eta[h]==j)a[1]=rem2(t[h],32);
    }
    return a;
}
int project(Coordinates a){
    assert(!(a[0]%2||a[1]%2));
    int key=1024;
    for(int x=1;x<16;x+=2)
        key=min(key,32*rem2(a[0]*x,32)+rem2(a[1]*x,32));
    return key;
}
struct Point {
    int code,sg;
    F val;
    Basis y;
    Point(F z,wave120::Colour c):code(c.code),sg(c.signature){
        val=times2(factor,z,32);
        F inv=power(z,95,16);
        assert(times2(z,inv,16)==::one);
        for(int g=1;g<8;g++)
           y[g]=times2(ratio[g],times2(act(g,z),inv,16),16);
    }
};
map<F,Point> points;
// W=2E in the lattice convention of octmultisix.cc.
using UnitList=vector<const Point*>;
UnitList units(const Basis&W,int mask){
    Slice S(strip(kernel(W,mask),2),2);
    UnitList out;
    if(S.empty)return out;
    auto odd=[](F z){
        int a=tr(times2(z,factor,64));
        assert(a%32==0);
        return a%64!=0;
    };
    bool any=mask!=255;
    if(!any){
        Slice R=S;R.shrink();
        for(auto z:R.R)if(odd(z))any=true;
    }
    S.each([&](F z){
        if(!any&&!odd(z))return false;
        z=normal(z,16);
        auto c=wave120::colour(z);
        if(c.signature>=0&&(c.signature==0)==(mask==255)){
            assert(c.signature<8);
            out.push_back(&points.try_emplace(z,z,c).first->second);
        }
        return false;
    });
    return out;
}
// Traces on H or on the two distinct translates in a group of four.
// The eight-position test has mask 254, the induction target mask 255.
Sums sums(const Point&a,int i,int j,int mask){
    Sums r{};
    int mate=-1;
    if(mask<254){
        for(int g=1;g<8&&mate<0;g++)if(sign(i^j,g)>0)
            for(int h=1;h<8;h++)if((mask>>h&1)&&sign(h^i,g)<0)mate=g;
        assert(mate>=0);
    }
    for(int g=1;g<8;g++){
        auto b=a.y[g];
        for(int n=0;n<2;n++){
            F f{};
            if(mate>=0)f=b+act(mate,b);
            else{
                for(int h=0;h<8;h++)if(sign(i^j,h)>0)f=f+act(h,b);
                if(mask==255)f=8*b-f;
            }
            r[2*g-2+n]=residue(f,16<<n);
            if(!n)b=times2(b,b,32);
        }
    }
    return r;
}
Sums combine(Sums x,const Sums&y){
    for(int h=0;h<14;h++)x[h]=residue(x[h]+y[h],16<<(h%2));
    return x;
}
struct Few{
    int sg,code,mask;
    Coordinates a;
    Sums b;
    bool operator<(const Few&y)const{
        return tie(sg,code,mask,a,b)<tie(y.sg,y.code,y.mask,y.a,y.b);
    }
};
// Type 8 for one free orbit, 4 for two groups of four,
// 0 for the separate test in a single orbit of nonunits.
struct Pattern{
    int type,sg,split,no3;
    bool operator<(const Pattern&y)const{
        return tie(type,sg,split,no3)<tie(y.type,y.sg,y.split,y.no3);
    }
};
int separator(int c){
    if(c==2||c==3)return 4;
    if(c==4537||c==4592||c==4593)return 2;
    return 0;
}
struct Tests{
    int i,j;
    set<Pattern> passed;
    using Targets=map<pair<int,Sums>,set<int>>;
    Targets full,four;
    void induction(const Basis&W){
        auto A=kernel(W,254);
        for(int n=0;n<3;n++)cut(A);
        Lattice L(32);
        for(auto z:A){
            auto a=coord(times2(power(rho,3,32),z,32),i,j);
            L.add({a[0],a[1]});
        }
        for(auto p:units(W,255)){
            auto a=coord(p->val,i,j);
            if(L.contains({a[0],a[1]}))
               passed.insert({0,0,separator(p->code),0});
            Sums t=sums(*p,i,j,255);
            full[{project(a),t}].insert(p->code);
            four[{project({2*a[0],2*a[1]}),t}].insert(p->code);
        }
    }
    void regular(const Basis&W){
        set<int> wanted;
        for(auto& [k,v]:full)wanted.insert(k.first);
        for(auto p:units(W,254)){
            if(p->sg==i||p->sg==j)continue;
            int k=project(coord(p->val,i,j));
            if(!wanted.count(k))continue;
            auto it=full.find({k,sums(*p,i,j,254)});
            if(it!=full.end())for(auto c:it->second)
                passed.insert({8,p->sg,separator(c),p->code!=c});
        }
    }
    void shorter(const Basis&W){
        set<Few> A;
        for(auto s:supports())if(s.d<7&&(s.mask>>i&1)&&(s.mask>>j&1)){
            auto R=units(W,s.mask);
            if(s.d==2)assert(R.empty());
            for(auto p:R)A.insert({p->sg,p->code,s.mask,coord(p->val,i,j),sums(*p,i,j,s.mask)});
        }
        for(auto&a:A)for(auto&b:A){
            if(b<a)continue;
            if(a.sg!=b.sg&&(a.sg==i||a.sg==j||b.sg==i||b.sg==j))continue;
            auto r=combine(a.b,b.b);
            set<int> keys;
            for(int h=1;h<16;h+=2)
               keys.insert(project({a.a[0]+h*b.a[0],a.a[1]+h*b.a[1]}));
            for(int k:keys){
                auto it=four.find({k,r});
                if(it==four.end())continue;
                assert(a.sg==b.sg);
                for(int c:it->second)
                   passed.insert({4,a.sg,separator(c),a.code!=c&&b.code!=c});
            }
        }
    }
    Tests(Basis E,int l,int k):i(l),j(k){
        for(auto& v:E)v=2*v;
        induction(E);regular(E);shorter(E);
    }
};

struct Spectral {
    set<array<int,3>> cuts;
    bool removes(const Pattern&t)const{
        for(int k:{0,t.sg})for(int s:{0,t.split})for(int z:{0,t.no3})
            if(cuts.count({k,s,z}))return true;
        return false;
    }
};
Profile profile(const LowRecord&r){
    auto a=r.p;
    for(auto&v:a){assert(v%(D/32)==0);v/=D/32;}
    for(int l:{0,1,2,14,15,16})assert(!a[l]);
    assert((32-a[7]+a[9])%2==0);
    // The spectral lists permit the whole complement of E_1 at five.
    int t=(32-a[7]+a[9])/2;
    Profile p{t};int h=1;
    for(int l:{12,13,3,5,4,6}){p[h++]=32-a[l];p[h++]=a[l];}
    for(int v:{a[11],2*t-32,a[10],a[8]})p[h++]=v;
    return p;
}
int modes(const LowRecord&r){
    const auto&x=r.p;
    if(x[0]||x[1]||x[2])return 0;
    int u=0;
    for(int l=3;l<=6;l++)if(x[l]){
        assert(x[l]==D/2);
        u=10*u+array<int,4>{2,3,6,7}[l-3];
    }
    assert(u==23||u==26||u==27||u==36||u==37);
    return u==37?0:u;
}
struct Summary{
    // Initial projections, initial lifts, feasible lift counts at
    // type 8, type 4, union of units, then nonunit transitive.
    array<ll,8> counts{};
    set<int> orders;
    void add(const LowRecord&r,int flags){
        auto&c=counts;
        c[0]++;c[1]+=r.ny;
        if(flags&1)c[2]+=r.ny;
        if(flags&2)c[3]+=r.ny;
        if(flags&3)c[4]+=r.ny;
        if(flags&4)c[5]+=r.ny;
        if(flags){c[6]++;c[7]+=r.ny;orders.insert(r.id);}
    }
};
using Cases=map<pair<Basis,int>,set<Pattern>>;
struct Reduction {
    map<Profile,Spectral> table;
    Cases cache;
    map<int,Summary> counts;
    explicit Reduction(istream&in){
        string line;
        while(getline(in,line)){
            istringstream s(line);
            array<int,3> a;Profile p;
            for(int&v:a)assert(s>>v);
            for(int&v:p)assert(s>>v);
            assert(table[p].cuts.insert(a).second);
        }
    }
    set<Pattern> apply(const LowRecord&r){
        int u=modes(r);assert(u);
        auto& tab=table[profile(r)];
        set<Pattern> out;
        if(tab.removes({0,0,0,0}))return out;
        assert(u!=36);
        auto [it,b]=cache.try_emplace({r.E,u});
        if(b)it->second=Tests(r.E,u/10,u%10).passed;
        for(auto&t:it->second)if(!tab.removes(t))out.insert(t);
        return out;
    }
    virtual void visit(const LowRecord&,const set<Pattern>&){}
    virtual ~Reduction()=default;
    void run(istream&in){
        LowRecord r;int size=0;
        while(r.read(in)){
            ++size;
            int u=modes(r);if(!u)continue;
            auto a=apply(r);int f=0;
            for(auto x:a)f|=x.type==8?1:x.type==4?2:4;
            counts[u].add(r,f);
            visit(r,a);
        }
        assert(size==14151&&in.eof());
        cout<<"Tests "<<cache.size()<<endl;
        for(auto&[k,s]:counts){
            cout<<"Pair "<<k;
            for(auto n:s.counts)cout<<" "<<n;
            cout<<" "<<s.orders.size()<<endl;
        }
    }
};
}
#ifndef OCTMULTIREGULAR_INCLUDE
int main(int n,char**c){
    assert(n==2);
    prepare();six120::C.init();reg120::setup();
    ifstream data("octmultiregular.txt"),in(c[1]);assert(data&&in);
    reg120::Reduction R(data);R.run(in);
}
#endif
