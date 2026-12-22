// A high phase compressed at three at conductor eight.
// C++17 with assertions. Arguments: catalog, input, output.
#define OCTMULTISEVENLOW_INCLUDE
#include "octmultisevenlow.cc"
namespace sevenhigh120 {
using namespace sevencontact120;
void run(const char*prefix,const char*source,const char*dest){
   low120::init();
   second120::normalizer=prod(global120::generators[4],global120::generators[4]);
   auto L=catalog(prefix);auto O=basefour::orders(5,0);
   ifstream f(source,ios::binary);ofstream out(dest,ios::binary);
   assert(f&&out);Signed a;
   int n=0,kept=0,count[2]={};sevencontact120::Check C;
   while(a.read(f)){
      ++n;
      auto&r=L.at(a.pos-1);auto&p=r.p;
      if(!p[0]&&!p[1]&&!p[2]&&p[3]==49152&&!p[4]&&!p[5]&&p[6]==49152){
          assert(p[9]==57344||p[9]==65536);
          bool full=p[9]==65536;++count[full];
          array<int,17> z={0,0,0,24,0,0,24,0,-6,full?32:28,0,-16,0,full?16:8,0,0,0};
          for(int i=0;i<17;i++)assert(p[i]==2048*z[i]);
          if(full)assert(abs(a.xy[11])==16);
          C.exclude(O,r,a);
      }else{a.write(out);++kept;}
   }
   out.close();assert(out&&f.eof()&&n==6946&&count[0]==68&&count[1]==72);
   cout<<"Lifts "<<count[0]<<" "<<count[1]<<" lattices "<<C.R.E.size()<<" remain "<<kept<<endl;
   cout<<"Systems "<<C.runs[3]<<" "<<C.runs[4]<<" matches "<<C.reaches<<" "<<C.linear<<endl;
}
}
#ifndef OCTMULTISEVENHIGH_INCLUDE
int main(int argc,char**argv){
    assert(argc==4);sevenhigh120::run(argv[1],argv[2],argv[3]);
    return 0;
}
#endif
