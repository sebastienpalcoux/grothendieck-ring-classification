// Constancy modulo four on the support of U_3. C++17 with assertions.
// Pass the catalog, incoming lifts, and the output path.
#define OCTMULTIDISJOINT_INCLUDE
#include "octmultidisjoint.cc"
namespace flat120{
using namespace disjoint120;
// Each group contributes three unit ratios on all eight translates.
// Equality on the three generators and all translates is sufficient.
using Values=array<unsigned,3>;
Values at(const array<int,12>&r){
   F x{};for(int k=0;k<7;k++)x[k]=r[4+k];
   auto p=local_row(x);
   for(auto&z:p)z=four120::Pair::shrink(z,r[3]);
   auto inv=p[0].inv();Values v{};
   for(int k=0;k<3;k++){
      int h=1<<k;
      auto t=p[h]*inv;
      for(int g=1;g<8;g++)
         if(!(p[g^h]-t*p[g]).div(4))return {256,0,0};
      v[k]=(t.a&3)+4*(t.b&3)+16*(t.c&3)+64*(t.d&3);
   }
   return v;
}
void flat(disjoint120::Check&S){
   vector<Values> codes(1);
   for(auto&r:S.R)codes.push_back(at(r));
   auto&L=S.lines;
   L.erase(remove_if(L.begin(),L.end(),[&](auto v){
       int k=v[0];assert(k>0);
       if(codes[k][0]==256)return true;
       for(int j:v)if(j&&codes[k]!=codes[j])return true;
       return false;
   }),L.end());
}
void verify(const LowRecord&r,const Signed&a){
   auto P=local_row(mirror120::column(r,a));
   for(int g=0;g<8;g++){
      assert(!P[g].pos());
      assert((P[g]-P[0]*U(sign(4,g))).div(4));
   }
}
void run(const char*catalogue,const char*file,const char*dst){
   low120::init();
   second120::normalizer=prod(global120::generators[4],global120::generators[4]);
   auto L=catalog(catalogue);auto O=basefour::orders(5,0);
   map<tuple<int,int,F>,vector<int>> groups;
   Clip C;vector<Signed> lifts;
   ifstream f(file,ios::binary);assert(f);
   Signed a;
   while(a.read(f)){
      auto&r=L.at(a.pos-1);auto&p=r.p;assert(other(p)==3);
      if(p[8]!=-14*2048||p[9]!=24*2048){lifts.push_back(a);continue;}
      assert(a.xy[10]==0||abs(a.xy[10])==16);
      int e=C.tighten(r,a,3);
      F x{3,p[10],p[11],p[12]>0,p[13]>0,p[9]==D,
         ll(D)*((D+p[9])/2+p[8])==2LL*p[8]*p[8]};
      assert(!a.xy[4]&&a.xy[8]==-16&&p[12]<=49152&&p[13]<=49152);
      groups[{r.id,e,x}].push_back(int(lifts.size()));
      lifts.push_back(a);
   }
   assert(f.eof()&&lifts.size()==12468);
   map<int,BG> tables;
   vector<int> keep(lifts.size(),1);int stage[4]{};
   for(auto&[key,J]:groups){
      auto [id,e,x]=key;int mx=x[1]/2048;
      auto&E=C.E.at(e);auto&r=L.at(lifts[J.front()].pos-1);
      System u;u.parity(O.at(id),E);u.known(r.p);
      auto&t=tables.try_emplace(e,E).first->second;
      disjoint120::Check S(mx,u,t);flat(S);
      for(int j:J){
         auto&a=lifts[j];auto&v=L.at(a.pos-1);
         verify(v,a);int i=S.test(v,a);stage[i]++;keep[j]=i==3;
      }
   }
   cout<<"Checks "<<C.E.size()<<" "<<groups.size();for(int i:stage)cout<<" "<<i;cout<<endl;
   ofstream o(dst,ios::binary);assert(o);set<int>pos,ids;set<Basis>E;
   for(int j=0;j<int(lifts.size());j++)if(keep[j]){
      auto&a=lifts[j];a.write(o);auto&r=L.at(a.pos-1);
      pos.insert(a.pos);ids.insert(r.id);E.insert(r.E);
   }
   o.close();assert(o);
   cout<<"Uniform "<<count(keep.begin(),keep.end(),1)<<" "<<pos.size()<<" "<<ids.size()<<" "<<E.size()<<endl;
}
}

#ifndef OCTMULTIFLAT_INCLUDE
int main(int c,char**v){
   assert(c==4);flat120::run(v[1],v[2],v[3]);
}

#endif
