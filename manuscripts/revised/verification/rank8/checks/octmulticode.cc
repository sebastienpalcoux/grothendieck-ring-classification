// Odd information for the common supports at valuation seven.
// Input catalog from octmultisplit and signed records and flags from
// octmultimirrorbound. Write one byte of tests per catalog entry.
#define OCTMULTIMIRROR_INCLUDE
#include "octmultimirror.cc"

namespace code120 {
using namespace mirror120;

// Bit 0 gives no contact for shorter groups, bit 1 for a regular group.
// A value 4 or 8 denotes the separator 2 or 4 respectively.
int check(const Basis&E,int mask,int kinds){
   auto W=doubled(E);
   auto[i,j]=labels(mask);
   int split=mask==5?4:mask==10?2:0;
   int ans=split*2;
   if(mask==3&&(kinds&1))ans|=1;
   constexpr int at[]={0,2,4,6,1,3,5,7};
   map<pair<int,int>,set<pair<int,F>>> targets;
   induction(W).each([&](F z){
      if(!six120::C.good(z,0,true))return false;
      auto p=second120::profile(z,0,true);assert(p);
      auto u=p->second;
      if(split){
         int G=second120::subgroup(u);
         for(int g=0;g<8;g++)if(G>>g&1)assert(sign(g,split)==1);
      }else if(mododd(act(6,u)-u,3)!=F{})ans&=~1;
      auto r=radical(residue(z,16));
      for(int k=1;k<16;k+=2)
          targets[{rem2(k*r[at[i]],16),rem2(k*r[at[j]],16)}]
             .emplace(p->first&1,u);
      return false;
   });
   assert(!targets.empty());
   if(kinds&2){
      assert(mask==3||mask==9);
      Slice(kernel(W,254),0).each([&](F z){
         if(!six120::C.good(z,0,false))return false;
         auto r=radical(residue(z,16));
         auto it=targets.find({rem2(r[at[i]],16),rem2(r[at[j]],16)});
         if(it==targets.end())return false;
         auto p=second120::profile(z,0,false);assert(p);
         for(int g=0;g<8;g++)assert(!it->second.count(
             {p->first&1,normalodd(act(g,p->second),3)}));
         return false;
      });
      ans|=2;
   }
   return ans;
}

void run(const char*catalog_file,const char*signed_file,
         const char*support_file,const char*out){
   low120::init();
   second120::normalizer=prod(global120::generators[4],global120::generators[4]);
   auto L=catalog(catalog_file);
   map<pair<Basis,int>,int> cases;
   vector<int> kinds(L.size());
   ifstream src(signed_file,ios::binary),flags(support_file,ios::binary);
   assert(src&&flags);
   Signed a;int n=0;
   while(a.read(src)){
      int f=flags.get();assert(f>=0);n++;
      if(!f)continue;
      auto&r=L.at(a.pos-1);
      int m=pairmask(r);assert(m);
      int k=(f&1)|(f>1?2:0);
      kinds[a.pos-1]|=k;
      cases[{r.E,m}]|=k;
   }
   assert(src.eof()&&n==2920823&&flags.get()<0&&flags.eof());
   array<int,9> count{};
   for(auto&[a,k]:cases){
      k=check(a.first,a.second,k);
      count.at(k)++;
   }
   ofstream dst(out,ios::binary);assert(dst);
   for(size_t i=0;i<L.size();i++){
      int k=0;
      if(kinds[i]){
         k=cases.at({L[i].E,pairmask(L[i])});
         if(k<4)k&=kinds[i];
      }
      dst.put(char(k));
   }
   dst.close();assert(dst);
   cout<<"Codes";
   for(auto c:count)cout<<" "<<c;
   cout<<endl;
}
}
#ifndef OCTMULTICODE_INCLUDE
int main(int argc,char**argv){
   assert(argc==5);
   code120::run(argv[1],argv[2],argv[3],argv[4]);
}
#endif
