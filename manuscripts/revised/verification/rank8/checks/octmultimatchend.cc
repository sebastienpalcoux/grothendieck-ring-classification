// Last pairs on the common support at valuation seven.
// Arguments: octmultisplit catalog and the octmultimatchmix records.
#define OCTMULTIMATCHMIX_INCLUDE
#include "octmultimatchmix.cc"

namespace matchgram120{
struct FinalJoin{
   Mix K;
   using Key=tuple<const Codes*,const Codes*,const Codes*>;
   map<Key,bool> found;
   explicit FinalJoin(const Basis&E):K(E,9){}
   // Only the three possible pairs of signature codes remain.
   bool test(const Codes&X,const Codes&Y,const Codes&T){
      assert(X.t==228&&Y.t==228);
      if(X.lambda!=Y.lambda)return false;
      auto[it,fresh]=found.try_emplace(make_tuple(&X,&Y,&T));
      if(!fresh)return it->second;
      for(auto&u:T.data)for(auto&v:X.data){
         const auto&a=v.first;
         if((a.q[0]&0x5555)!=u.first.q[0])continue;
         int r=K.G.want(u.first.r,X.t,a.r,Y.t);
         if(r<0)continue;
         auto q=Y.data.find({r,u.first.z-a.z,a.q});
         if(q==Y.data.end())continue;
         for(int x:v.second)for(int y:q->second){
            if((x==9&&(y==9||y==20))||(x==20&&y==9)||(x==26&&y==26)){
               it->second=true;return true;
            }
         }
      }
      return false;
   }
};
bool divides(const F&x,const Rows&L){
   return (x[L.u]+x[L.v])%32==0&&(x[L.u]-x[L.v])%32==0;
}
void finish(const char*catalog_file,const char*signs){
   low120::init();
   second120::normalizer=prod(global120::generators[4],global120::generators[4]);
   auto catalog_rows=catalog(catalog_file);
   auto O=basefour::orders(5,0);
   map<Basis,map<int,map<F,int>>> D;
   int count3=0,count7=0;
   ifstream f(signs,ios::binary);assert(f);
   Signed a;
   while(a.read(f)){
      int p=a.pos-1;
      auto&r=catalog_rows.at(p);
      if(pairmask(r)==3){++count3;continue;}
      assert(pairmask(r)==9);
      ++count7;
      // The common support is shape 3, encoded by bit 8.
      D[r.E][p][column(r,a)]=8;
   }
   assert(f.eof()&&count3==5558&&count7==94996);
   long long positions=0,columns=0,pairs=0,exceptional=0;
   for(auto&[E,M]:D){
      FinalJoin J(E);
      for(auto&[p,X]:M){
         ++positions;
         auto&r=catalog_rows.at(p);
         Rows L(9,r,O.at(r.id),X);
         for(auto&[a,t]:X){
            ++columns;
            auto&T=J.K.get({256,a});
            Profile profile(r,2,7,a);
            L.each(profile,t,[&](int k,const Part&b,const Part&c,const array<Value,4>&){
               assert(k==3&&b.b<0&&c.b<0);
               ++pairs;
               auto&e=L.rows.at(b.a);
               auto&f=L.rows.at(c.a);
               assert(e.t==228&&f.t==228);
               auto g=local_row(e.x)[0],z=local_row(f.x)[0];
               // Equal 64 c mod 2 forces the two divisibilities
               // on each x by the translated sum on A.
               if((g-z).div(4)&&(!divides(e.x,L)||!divides(f.x,L)))return false;
               ++exceptional;
               auto&U=J.K.get(L,b);
               auto&V=J.K.get(L,c);
               assert(!J.test(U,V,T));
               return false;
            });
         }
      }
   }
   cout<<"Last pair "<<D.size()<<" "<<positions<<" "<<columns<<" "
       <<pairs<<" "<<exceptional<<endl;
}
}
#ifndef OCTMULTIMATCHEND_INCLUDE
int main(int n,char**argv){
   assert(n==3);
   matchgram120::finish(argv[1],argv[2]);
}
#endif
