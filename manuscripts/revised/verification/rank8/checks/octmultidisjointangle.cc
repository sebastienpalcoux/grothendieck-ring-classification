// Contact at three and five on two disjoint supports. C++17 with assertions.
#define OCTMULTISCALAR_INCLUDE
#include "octmultiscalar.cc"
namespace disjointangle120 {
using namespace scalar120;
void run(const char *path,const char *file){
   low120::init();
   second120::normalizer=prod(global120::generators[4],global120::generators[4]);
   auto L=catalog(path);Clip C;
   ifstream f(file,ios::binary);assert(f);
   Signed a;int count=0;
   while(a.read(f)){
       auto&r=L.at(a.pos-1);assert(other(r.p)==3);
       C.tighten(r,a,3);count++;
   }
   assert(f.eof()&&count==15802);
   int stats[2]{};
   for(auto&E:C.E){
      Bank Z(E);
      for(int k:{0,4})for(auto&v:Z.load(k)){
         if(k&&v.code!=4)continue;
         F z=v.z;assert(residue(z,2)==::one);
         auto p=second120::profile(z,0,!k);assert(p);
         int m=p->first;assert((m&3)==(k?1:0));
         auto&t=six120::C.masks[m];
         F iz=normal(mul(z,t.inv,16),16);
         auto&u=six120::C.H.at(pack4(iz));assert(u.size()==1);
         F h=normalodd(prod(u.front().second,t.b),5);
         F b=mododd(radical(h),5);
         for(int i=0;i<8;i++)assert((b[i]!=0)==(i==(k?4:6)));
         stats[k>0]++;
      }
   }
   cout<<"Contact "<<C.E.size()<<" "<<stats[0]<<" "<<stats[1]<<endl;
}
}
#ifndef OCTMULTIDISJOINTANGLE_INCLUDE
int main(int c,char**v){
   assert(c==3);disjointangle120::run(v[1],v[2]);
}
#endif
