// Dyadic test when the diagonal at five fixes the primitive phases.
// C++17 with assertions. Inputs: projection catalog and signed lifts.
#define OCTMULTISCALAR_INCLUDE
#include "octmultiscalar.cc"
namespace fixedphase120 {
using namespace scalar120;
void run(const char *catalogue,const char *src){
   low120::init();
   second120::normalizer=prod(global120::generators[4],global120::generators[4]);
   auto L=catalog(catalogue);
   ifstream f(src,ios::binary);assert(f);
   Clip C;
   Signed a;int n=0;
   while(a.read(f)){
      auto&r=L.at(a.pos-1);
      assert(other(r.p)==3&&r.p[3]==D/2&&r.p[4]==D/2);
      assert(!r.p[5]&&!r.p[6]&&a.xy[8]==-16);
      assert(!a.xy[10]||abs(a.xy[10])==16);
      ++n;C.tighten(r,a,3);
   }
   assert(n==11080&&f.eof());
   F u=basis[3]-3*::x,t=prod(u,basis[2]-2*::one);
   F r{},s{};r[4]=s[6]=4;
   assert(radical(u)==r&&radical(t)==s);
   int c=0,d=0;
   for(auto&E:C.E){
      int x=32,y=32;
      for(auto v:E){
         x=gcd(x,pairing(u,v));y=gcd(y,pairing(t,v));
      }
      assert(x==8&&y==8);
      Bank Z(E);
      for(auto&v:Z.load(4)){
         if(v.code!=4&&v.code!=13)continue;
         (v.code==4?c:d)++;
         auto z=v.z;
         // h=1: h(4(z)/z) and 4(z)/z disagree modulo eight.
         auto diff=residue(times2(act(5,z),z,8)-times2(act(4,z),act(1,z),8),8);
         assert(diff!=F{});
      }
   }
   cout<<"Primitive test "<<n<<" "<<C.E.size()<<" "<<c<<" "<<d<<endl;
}
}
#ifndef OCTMULTIFIXEDPHASE_INCLUDE
int main(int argc,char**argv){assert(argc==3);fixedphase120::run(argv[1],argv[2]);}
#endif
