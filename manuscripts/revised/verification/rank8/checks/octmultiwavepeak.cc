// The last signed coordinates and the primitive columns at 24,120.
// Run with the j=2 output of octmultisparse.cc.
#define OCTMULTIWAVE_INCLUDE
#include "octmultiwave.cc"
namespace peak120 {
using wave120::Profile;
using namespace low120;
struct Mesh {
    int a,b;
    explicit Mesh(const Basis&E){
        F r=prod(basis[3]-3*::x,basis[2]-2*::one);
        F t=prod(r,2*::phi-::one);
        int g=32,h=32;
        for(auto v:E){
            g=gcd(g,pairing(r,v));
            h=gcd(h,pairing(t,v));
        }
        a=32/g;b=32/h;
        // Separate the factors in the unramified retraction.
        if(a!=b){
           bool distinct=false;
           for(auto v:E)if((a*pairing(r,v)+b*pairing(t,v))%64)distinct=true;
           assert(distinct);
        }
    }
};
Profile key(const Spec& u){
    Profile p{};
    int k=0;
    for(int i:{42,44,62,66,59}){
        assert(!(u[i]%(D/16)));p[k++]=u[i]/(D/16);
    }
    return p;
}
bool select(const LowRecord&r){
    auto &a=r.p;
    if(!r.ny||a[4]!=D/2||a[6]!=D/2)return false;
    for(int i:{0,1,2,3,5})if(a[i])return false;
    return true;
}
struct Peak:Visitor {
    map<Basis,Mesh> cache;
    map<Profile,array<int,6>> pass;
    set<int> orders;
    set<Basis> lattices;
    virtual void remaining(const Assignment&){}
    void visit(const Assignment&s)override{
        auto p=key(s.u);
        auto &[n,int24,half24,both,cut,keep]=pass[p];++n;
        auto &grid=cache.try_emplace(s.E,s.E).first->second;
        auto a=grid.a,b=grid.b;
        int x=s.u[off+Y12+4],y=s.u[off+Y12+5];
        int level=0;
        if(a==8&&b==8){
            assert(!x&&!y);
            level=1;++int24;
        }else if(p==Profile{8,0,0,-6,16}){
            assert((a==4&&b==4)||(!x&&!y&&a*b==8&&(a==4||b==4)));
            level=2;++both;
        }else if(p==Profile{4,12,4,-6,16}&&a==4&&b==4&&
                ((!x&&!y)||(! (x+y)&&abs(x)==D/2))){
            level=1;++half24;
        }
        if(level){
            Eql H=s.eq;
            s.L.eq(H,{},6*next120::radical_form(6),{},32);
            if(level==2)s.L.eq(H,{},30*next120::radical_form(7),{},32);
            if(!s.L.ok(H)){++cut;return;}
        }
        ++keep;orders.insert(s.id);lattices.insert(s.E);
        remaining(s);
    }
    void report(){
        int n=0,profiles=0;
        for(auto&[p,c]:pass){
            cout<<"Grid";for(int x:p)cout<<" "<<x;
            for(int x:c)cout<<" "<<x;
            cout<<endl;
            if(c.back()){profiles++;n+=c.back();}
        }
        cout<<"Remaining "<<n<<" "<<profiles<<" "<<orders.size()<<" "<<lattices.size()<<endl;
    }
};
void run(istream&in,Peak&v){
    low120::init();
    auto O=basefour::orders(5,2);
    map<int,vector<LowRecord>> pool;
    LowRecord r;int m=0;
    while(r.read(in))if(select(r)){pool[r.id].push_back(r);++m;}
    assert(m==801);
    Counts c{}; Bounds32 cost;addweights(cost);
    for(auto&[id,z]:pool)replay(2,O[id],z,cost,c,v);
    cout<<"Signed "<<m;
    for(int i=8;i<=15;i++)cout<<" "<<c[i];
    cout<<endl;
    v.report();
}
}
#ifndef OCTMULTIWAVEPEAK_INCLUDE
int main(int n,char**c){
    assert(n==2);ifstream in(c[1]);assert(in);
    peak120::Peak v;peak120::run(in,v);
}
#endif
