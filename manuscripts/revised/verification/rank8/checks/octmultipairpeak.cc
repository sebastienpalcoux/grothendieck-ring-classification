// The two primitive modes 24,120 for the further pairs at v2(D)=7.
// C++17 with assertions. The signed records and shape bytes have
// the input format. Output one extra byte per record for the cases.
#define OCTMULTIPAIRJOINT_INCLUDE
#include "octmultipairjoint.cc"

namespace pairpeak120{
using namespace liftpair120;
using pairwhole120::Universal;
using pairwhole120::Global;
using four120::Odd;

struct Mesh{
    int a,b;
    explicit Mesh(const Basis&E){
        F u=prod(basis[3]-3*::x,basis[2]-2*::one);
        F t=prod(u,2*::phi-::one);
        int g=32,h=32;
        for(auto v:E){
            g=gcd(g,pairing(u,v));h=gcd(h,pairing(t,v));
        }
        a=32/g;b=32/h;
        assert((a==4||a==8)&&b==4);
        if(a!=b){
            bool distinct=false;
            for(auto v:E)if((a*pairing(u,v)+b*pairing(t,v))%64)distinct=true;
            assert(distinct);
        }
    }
    static bool odd(int i,int j,const Basis&E,const Universal&A){
        Global G(i,j,E,A);
        set<int> K;
        for(auto&[k,v]:A.ids)if(k[0]==i)K.insert(k[1]);
        for(int b:K)if(G.regular(0,b))return true;
        return false;
    }
    bool odd7=false;
    Mesh(const Basis&E,const Universal&A):Mesh(E){
        assert(!odd(3,7,E,A));odd7=odd(7,3,E,A);
    }
};

// Bit 1 both sharp, 2 only 24 sharp, 4 a mixed primitive pair.
int cases(Odd&O,const LowRecord&r,const Signed&a,const Mesh&M,const Basis&E){
    assert(!a.xy[4]&&!(a.xy[10]*a.xy[11]));
    assert(!a.xy[10]||M.a==4);
    assert(!a.xy[11]||abs(a.xy[11])==16);
    bool last=r.p[12]==16*2048&&r.p[13]==0&&r.p[9]==28*2048;
    auto H=O.H;low120::impose(H,E,0);
    O.add(H,a.restore(r));assert(O.ok(H));
    auto ok=[&](int x,int u,int y,int v){
        auto N=H;
        O.eq(N,{},6*next120::radical_form(6),{},x,u);
        O.eq(N,{},30*next120::radical_form(7),{},y,v);
        return O.ok(N);
    };
    int ret=ok(32,1,32,1);
    if(!last&&ok(32,1,0,8192))ret|=2;
    if(!last&&M.a==4&&a.xy[11]&&
       (ok(0,4096,0,2048)||ok(8,4096,16,2048)))ret|=4;
    return ret;
}
void reduce(int&kind,int&shape,bool odd7){
    if((shape&7)==1)kind&=~4;
    if(!odd7&&(shape&56)==8)kind&=~2;
    if(kind==4)shape&=~1;
    if(kind==2&&!odd7)shape&=~8;
}
void run(char**argv){
    pairsieve120::init();
    auto L=catalog(argv[1]);auto O=basefour::orders(5,0);
    ifstream src(argv[2],ios::binary),fl(argv[3],ios::binary);
    ofstream dst(argv[4],ios::binary),fo(argv[5],ios::binary),fk(argv[6],ios::binary);
    assert(src&&fl&&dst&&fo&&fk);
    Signed a;Clip c;
    Universal A;
    map<int,Odd> orders;
    map<int,Mesh> grids;
    map<int,int> seen,passed;
    set<int>P,I;
    set<Basis>E;
    int n=0,m=0;
    while(a.read(src)){
        int b=fl.get(),kind=0;++n;
        assert(0<b&&b<=64);
        auto&r=L.at(a.pos-1);
        if(pairmask(r)==10){
            assert(b!=64);
            int i=c.tighten(r,a,other_label(10));
            auto&Q=grids.try_emplace(i,c.E[i],A).first->second;
            auto&T=orders.try_emplace(r.id,5,0,O.at(r.id)).first->second;
            kind=cases(T,r,a,Q,c.E[i]);seen[kind]++;
            reduce(kind,b,Q.odd7);
            if(!kind)continue;
            assert((b&7)&&(b&56));passed[kind]++;
        }
        a.write(dst);fo.put(char(b));fk.put(char(kind));
        P.insert(a.pos);I.insert(r.id);E.insert(r.E);m++;
    }
    dst.close();fo.close();fk.close();
    assert(src.eof()&&fl.get()==-1&&dst&&fo&&fk&&n==13494);
    for(int i=0;i<8;i++)if(seen[i]||passed[i])
       cout<<"Cases "<<i<<" "<<seen[i]<<" "<<passed[i]<<endl;
    cout<<"Retained "<<m<<" "<<P.size()<<" "<<I.size()<<" "<<E.size()<<endl;
}
}
#ifndef OCTMULTIPAIRPEAK_INCLUDE
int main(int argc,char**argv){
    assert(argc==7);
    pairpeak120::run(argv);
}
#endif
