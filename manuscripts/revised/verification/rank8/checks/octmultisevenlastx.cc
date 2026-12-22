// The last profile with b8=3/4 and first-level Weyl support.
// C++17 with assertions. Arguments: catalog, input, output.
#define OCTMULTISEVENPIECES_INCLUDE
#include "octmultisevenpieces.cc"
namespace sevenlastx120 {
using namespace sevencontact120;
void run(const char*prefix,const char*source,const char*dest){
   low120::init();
   second120::normalizer=prod(global120::generators[4],global120::generators[4]);
   auto L=catalog(prefix);auto O=basefour::orders(5,0);
   ifstream f(source,ios::binary);ofstream out(dest,ios::binary);
   assert(f&&out);Signed a;
   int n=0,kept=0,count=0;ll rows[3]{};sevencontact120::Check C;
   while(a.read(f)){
      ++n;
      auto&r=L.at(a.pos-1);auto&p=r.p;
      if(!p[0]&&!p[1]&&!p[2]&&p[3]==49152&&p[4]==16384&&!p[5]&&p[6]==32768){
          ++count;
          int u0=p[8]/2048,v=p[9]/2048;
          assert((u0==-6&&(v==28||v==32))||(u0==-10&&v==32));
          array<int,17> z={0,0,0,24,8,0,16,0,u0,v,0,-16,0,0,0,0,0};
          for(int i=0;i<17;i++)assert(p[i]==2048*z[i]);
          assert(a.xy[11]==0);
          C.exclude(O,r,a);
          Traits t(r,a,3);
          int e=C.R.get(r,a,t.h,3);assert(e>=0);
          auto E=C.R.E.at(e);
          Low u=C.systems.at({r.id,E});
          u.known(p);impose(u,t.b,a);
          if(exact(u,60)<6)assert(C.R.get(r,a,t.h,4)<0);
          t.tighten(u);
          sevenpieces120::Columns Q(t);Q.gen(u,false);
          assert(!Q.count[2]);
          if(u0==-10){
             assert(!Q.count[0]);
             XList M(t,2);M.generate(u);
             for(auto&q:M.rows)if(q.x[2])assert(q.s*q.x[2]*q.x[2]>=1024);
          }
          for(int i=0;i<3;i++)rows[i]+=Q.count[i];
      }else{a.write(out);++kept;}
   }
   out.close();assert(out&&f.eof()&&n==6614&&count==86);
   assert(C.signs3.size()==C.R.E.size());
   for(auto&v:C.signs3)sevenpieces120::no_unit(v.second);
   cout<<"Lifts "<<count<<" lattices "<<C.R.E.size()<<" remain "<<kept<<endl;
   cout<<"Rows "<<rows[0]<<" "<<rows[1]<<" "<<rows[2]<<endl;
   cout<<"Systems "<<C.runs[3]<<" "<<C.runs[4]<<" matches "<<C.reaches<<" "<<C.linear<<endl;
}
}
#ifndef OCTMULTISEVENLASTX_INCLUDE
int main(int argc,char**argv){
    assert(argc==4);sevenlastx120::run(argv[1],argv[2],argv[3]);
    return 0;
}
#endif
