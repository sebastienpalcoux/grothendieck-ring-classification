// A single triple at valuation seven. C++17 with assertions.
// Arguments: projection catalog, signed input, signed output.
#define OCTMULTISEVENCONTACT_INCLUDE
#include "octmultisevencontact.cc"
namespace sevenforty120 {
using namespace sevencontact120;
// Radical coordinates in order 40,24,120.
void span(const Basis&E,const Basis&O){
   int V=1;
   auto add=[&](F z,int d){
      auto y=radical(z);int p=0;
      for(int i:{5,6,7}){
          assert(y[i]%(8<<d)==0);
          p=2*p+rem2(y[i]/(8<<d),2);
      }
      int w=V;for(int i=0;i<8;i++)if(w>>i&1)V|=1<<(i^p);
   };
   for(auto z:E)add(z,0);
   for(auto z:O)for(int i=0;i<=5;i++){
       add(z,i);
       z=times2(z,z,4096);
   }
   assert(V==255);
}
void run(const char*prefix,const char*source,const char*dest){
   low120::init();
   second120::normalizer=prod(global120::generators[4],global120::generators[4]);
   auto L=catalog(prefix);auto O=basefour::orders(5,0);
   ifstream f(source,ios::binary);ofstream out(dest,ios::binary);
   assert(f&&out);Signed a;
   int n=0,kept=0,count=0;
   Restrict R;
   while(a.read(f)){
       ++n;
       auto&r=L.at(a.pos-1);auto&p=r.p;
       if(p[0]||p[1]||p[2]){a.write(out);++kept;continue;}
       ++count;
       array<int,17> z={0,0,0,0,16,8,24,0,-10,32,0,0,8,8,0,0,0};
       for(int i=0;i<17;i++)assert(p[i]==2048*z[i]);
       for(int i=2;i<12;i++)assert(a.xy[i]==0);
       Traits t(r,a,3);
       assert(bmin(t.b)==3);
       int e=R.get(r,a,t.h,3);assert(e>=0);
       auto E=R.E.at(e);
       span(E,O.at(r.id));
       Low u;u.parity(O.at(r.id),E);u.known(p);
       impose(u,t.b,a);assert(exact(u,60)>=6);
       t.tighten(u);
       System::Row w{};w[10]=u.m>>5;assert(!u.T.add(w));
   }
   out.close();assert(out&&f.eof()&&n==6528&&count==12);
   cout<<"Triple "<<count<<" lattices "<<R.E.size()<<" remain "<<kept<<endl;
}
}
#ifndef OCTMULTISEVENFORTY_INCLUDE
int main(int argc,char**argv){
    assert(argc==4);sevenforty120::run(argv[1],argv[2],argv[3]);
    return 0;
}
#endif
