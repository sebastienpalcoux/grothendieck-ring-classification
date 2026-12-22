#include "oct40odd.hpp"

// Determine whether all compatible residues at three have
// projective stabilizer contained in ker chi_8.
namespace Three {
using Pair=pair<F,F>;
set<Basis> exceptional;
F res(F a){for(auto& t:a)t=(t%3+3)%3;return a;}
F pow3(F a,int h){
   F b=one;
   for(int j=0;j<h;j++)b=res(prod(a,b));
   return b;
}
Pair times(Pair x,Pair y){
   F a=res(prod(x.second,y.second));
   return {normal(mul(x.first,y.first,16),16),min(a,res((-1)*a))};
}
void load(){
   Pair id{one,one};
   set<Pair> subgroup={id};
   for(int i=1;i<8;i++){
      Pair h=times(id,{power(gen[i],6,16),pow3(gen[i],30)});
      auto prev=subgroup;
      for(Pair a=h;!prev.count(a);a=times(a,h))
         for(Pair b:prev)subgroup.insert(times(a,b));
   }
   Data data(2,16);
   auto allowed=classes(2,16);
   for(int k=0;k<4;k++)for(int m=0;m<256;m++){
      int s=signmask(piK)^(k%2?signmask(r5):0);
      F a=power(r5,k,16),b=pow3(r5,k);
      for(int i=0;i<8;i++)if(m>>i&1){
          s^=signmask(gen[i]);
          a=mul(a,gen[i],16);b=res(prod(b,gen[i]));
      }
      if(s)continue;
      Pair t={power(a,33,16),pow3(prod(piK,b),5)};
      for(Pair u:subgroup){
         auto [w,z]=times(t,u);
         if(!allowed.count(w))continue;
         bool ok=true;
         for(int g=4;g<8;g++){
             F h=res(act(g,z));
             if(h==z||h==res((-1)*z))ok=false;
         }
         if(ok)continue;
         F v=power(w,95,16);
         Lattice L(16);
         for(auto h:data.translates(w))L.add(mul(h,v,16));
         exceptional.insert(L.a);
      }
   }
}
bool fixed8(Basis A){
    Lattice T(16);
    T.a=A;
    for(const auto& B:exceptional){
        bool bad=true;
        for(F b:B)if(!T.contains(b)){bad=false;break;}
        if(bad)return false;
    }
    return true;
}
}

int main(){
  prepare();scan();initbasis();Odd::load();Three::load();
  for(int j:{0,2})for(int e=1;e<=(j?4:3);e++){
    ll count[7]{};
    int u=-1,q=1<<e;
    for(auto A:orders(j,e)){
      u++;
      auto V=pairs(q,j,A);
      if(V.empty())continue;
      Stats S;
      Gram G(A);Parity P(q,A);Even E(q,A);
      optional<Odd::Global> D;
      bool fixed=e==4&&j==2&&Three::fixed8(A);
      for(auto& [g,C]:V){
        count[0]+=C.size();
        auto W=Masses(q,g,G.H,S).out;
        for(Pair p:C){
           Signed s(P,p);if(!s.ok)continue;
           for(auto& a:W){
              count[1]++;
              if(!generates(a))continue;
              count[2]++;
              Signed::Test T(s,a);
              bool h=false,l=false;
              T.accept=[&](){
                 h=true;Even::Check t(E,T);
                 t.accept=[&](){
                    l=true;
                    Local L(q,j);
                    L.fill(p.c,p.b,a,T.b,t.z[0],t.z[1]);
                    if(L.run())return false;
                    assert(e>=3&&j==2);
                    if(!D)D.emplace(q,j,u,A);
                    if(!D->test(p.c,p.b,a))return true;
                    count[6]++;
                    cout<<"! "<<e<<" "<<j<<" "<<u<<" ";
                    put(cout,p.c);put(cout,p.b);put(cout,a);
                    put(cout,T.b);put(cout,t.z[0]);put(cout,t.z[1]);
                    cout<<fixed<<'\n';
                    return true;
                 };
                 return t.run();
              };
              if(T.run()==4)count[5]++;
              count[3]+=h;count[4]+=l;
           }
        }
      }
    }
    cout<<"counts "<<e<<" "<<j<<" ";put(cout,count);cout<<endl;
  }
}
