// Conductor 120, nonintegral pair at valuation seven, final test.
// C++17 with assertions. Projection catalog and octmultihalfrow lifts.
#define OCTMULTIHALFROW_INCLUDE
#include "octmultihalfrow.cc"
namespace halfclose120 {
using namespace adj120;
using Pattern=array<uint8_t,36>;
using Entries=map<Pattern,int>;

// Record the coordinate products modulo 16, with a bit mask for the
// two values 0 and 4 of J_2(z) modulo eight on each off-induction group.
Entries pool(const Basis&E,Tag t,const F&x){
    Entries L;
    int s=t[0],n=t[4];
    auto W=doubled(E);
    auto c=scalar120::Terms(x,0,n).c;
    auto push=[&](F z){
        if(residue(z,2)!=::one||!six120::C.good(z,0,!s))return;
        int code=1;
        if(s){
            int j=rem2(radical(z)[4],8);
            assert(j==0||j==4);code=1<<(j/4);
        }
        for(int m=1;m<16;m+=2){
            Pattern u{};
            for(int g=0;g<(s==4?4:8);g++){
                int w=s==4?2:s==8?int(sign(5,g)>0):4*int(sign(5,g)>0)+32*int(!g);
                if(!w)continue;
                auto h=residue(times2(m*act(g,z),c[g],32)-::one,32);
                for(auto&v:h){assert(v%2==0);v/=2;}
                int k=0;
                for(int i=0;i<8;i++)for(int j=0;j<=i;j++)
                   {u[k]=(u[k]+w*h[i]*h[j])&15;++k;}
            }
            L[u]|=code;
        }
    };
    if(!s){
        induction(W).each([&](F z){push(residue(z,16));return false;});
    }else{
        assert((s==4||s==8)&&n==8);
        auto R=kernel(W,section120::mask(t));for(int i=0;i<8;i++)cut(R);
        F q=power(half(prod(prod(rho,rho),prod(rho,rho))),2,16);
        Slice(R,8).each([&](F z){push(times2(q,residue(z,16),16));return false;});
    }
    return L;
}
bool possible(const Entries&V,const Entries&D,const Entries&B){
    for(auto&[v,r]:V)for(auto&[d,u]:D)for(auto&[b,y]:B){
        Pattern z;
        for(int k=0;k<36;k++)z[k]=(-v[k]-d[k]-b[k])&15;
        auto it=B.find(z);if(it==B.end())continue;
        for(int i=0;i<2;i++)if((u>>i)&1)for(int j=0;j<2;j++)if((y>>j)&1)
            if((it->second>>(i^j^1))&1)return true;
    }
    return false;
}
void run(const char*file,const char*src){
    low120::init();
    second120::normalizer=prod(global120::generators[4],global120::generators[4]);
    auto L=catalog(file);
    Clip C;
    using Bank=pair<Entries,Entries>;
    map<Basis,Bank> bank;
    ifstream f(src,ios::binary);assert(f);
    Signed a;int n=0;
    while(a.read(f)){
        ++n;
        auto&r=L.at(a.pos-1);
        auto R=halfsign120::cut2(C.E.at(C.tighten(r,a,7)));
        auto E=split120::dual(split120::scale(R,split120::column(r,a,0),32));
        auto[it,fresh]=bank.try_emplace(E);
        auto&[D,B]=it->second;
        if(fresh){
            auto build=[&](const pair<Tag,F>&p){return pool(E,p.first,p.second);};
            D=build(halfrow120::big);B=build(halfrow120::small);
            assert(D.size()==12&&B.size()==1044);
        }
        auto I=pool(E,{},mirror120::column(r,a));
        assert(I.size()==1&&!possible(I,D,B));
    }
    assert(f.eof()&&n==18);
    cout<<"Products "<<bank.size()<<" "<<n<<" 0"<<endl;
}
}
#ifndef OCTMULTIHALFCLOSE_INCLUDE
int main(int n,char**v){
    assert(n==3);halfclose120::run(v[1],v[2]);
}
#endif
