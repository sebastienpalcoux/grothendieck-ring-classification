// Proper supports when the first coefficient at eight attains its bound.
// Inputs are the projections of octmultisplit and the first two streams of
// octmultiscale.  C++17 with assertions.
#define OCTMULTICLIP_INCLUDE
#include "octmulticlip.cc"
namespace proper120 {
using namespace clip120;
void chars(const Basis&E){
    auto R=kernel(doubled(E),section120::mask({4,1,0,6,4}));
    for(int i=0;i<4;i++)cut(R);
    int mask=0;
    Slice(R,4).each([&](F z){
        if(!six120::C.good(z,4,false))return false;
        auto p=second120::profile(z,4,false);assert(p);
        int s=six120::C.masks[p->first].sig;
        if(s&1)s^=255;
        if(s==240){
            assert(!leading2(p->first,p->second));mask|=1;
        }else{
            assert(s==90);mask|=2;
        }
        return false;
    });
    assert(mask==3);
}
void test(const vector<Basis>&O,const LowRecord&r,const Basis&E,
          GlobalLists&g){
    auto&p=r.p;
    System u;u.parity(O.at(r.id),E);u.known(p);
    assert(u.divisible(64));
    LocalLists A(u,3,p[10]/2048);
    int bits=0;
    for(auto&plan:A.plans){
        int t=0;bool odd=false;
        for(auto&v:plan){
            t+=v[0]*v[2]*v[2];
            if((v[1]+v[2])%2)odd=true;
        }
        if(t==8&&!odd)continue;
        if(!g.passes(plan))continue;
        assert(plan.size()==2);
        for(auto&v:plan)assert(v[0]==4&&v[1]==1&&v[2]<=1&&v[3]==6&&v[4]==4);
        bits|=1<<t;
    }
    assert(bits==17);
}
void run(const char*prefix,const char*file,const char*flags){
   low120::init();second120::normalizer=prod(global120::generators[4],global120::generators[4]);
   auto L=catalog(prefix);auto O=basefour::orders(5,0);
   ifstream f(file,ios::binary),g(flags,ios::binary);assert(f&&g);
   Signed a;Clip C;
   map<F,int> seen;map<int,GlobalLists> bank;
   int n=0;array<int,2> counts{};
   while(a.read(f)){
       int k=g.get();assert(k>=0&&k<=3);++n;
       auto&r=L.at(a.pos-1);auto&p=r.p;
       if(!(k&2)||other(p)!=3||abs(p[10])!=D/2)continue;
       counts[p[10]>0]++;
       int e=C.tighten(r,a,3);
       F key{e,r.id,p[10],p[11],p[12]>0,p[13]>0,p[9]==D,
             ll(D)*((D+p[9])/2+p[8])==2LL*p[8]*p[8]};
       seen.try_emplace(key,a.pos-1);
   }
   assert(n==1661190&&f.eof()&&g.get()<0);
   for(auto&[k,p]:seen){
       auto&e=C.E.at(k[0]);
       auto[it,b]=bank.try_emplace(k[0],e,3);
       if(b){assert(Check(e).allowed&8);chars(e);}
       test(O,L.at(p),e,it->second);
   }
   cout<<"Proper "<<counts[0]<<" "<<counts[1]<<" "<<C.E.size()<<" "<<seen.size()<<endl;
}
}
#ifndef OCTMULTIPROPER_INCLUDE
int main(int argc,char**argv){
    assert(argc==4);proper120::run(argv[1],argv[2],argv[3]);
}
#endif
