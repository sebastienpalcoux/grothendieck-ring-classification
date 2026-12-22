// C++17 with assertions. Projections onto two binary modes at q=64.
#define OCTMULTIUNITTRACE_INCLUDE
#include "octmultiunittrace.cc"

namespace slopes120 {
using namespace unittrace120;
constexpr int stages=13; // through 2521
const set<int> indices={1120,1145,1147,1149,1151};
constexpr array<pair<int,int>,4> pairs={{{2,3},{2,6},{2,7},{3,7}}};
F coordinates(F z,int n){
   auto a=radical(mul(residue(z,64),power(rho,n,64),64));
   F t{};
   for(int i=0;i<8;i++)t[eta[i]]=rem2(a[i],64);
   return t;
}
bool congruences(F z,int n,int kernel){
   z=residue(z,16);
   auto inv=power(z,95,16);
   assert(mul(z,inv,16)==one);
   for(int g=1;g<8;g++){
       F t=power(half(prod(act(g,rho),invrho)),n,16);
       auto u=mul(mul(t,inv,16),residue(act(g,z),16),16);
       F r=(-4*sign(2,g))*one;
       for(int h=0;h<8;h++)if(sign(kernel,h)>0)r=r+act(h,u);
       if(residue(r,16)!=F{})return false;
   }
   return true;
}
void even(Basis W){
   auto R=kernel(W,254);
   for(int n=0;n<=10;n++){
      if(n==2||n==6||n==10){
         for(auto w:R){
             auto u=coordinates(w,n);
             if(n==2)assert(u[2]%4==0);
             if(n==6)assert(u[2]%8==0);
             if(n==10)assert(u[3]%16==0);
         }
      }
      auto A=R;
      auto v=adapt(A);
      if(n<6)assert(n==2||v[0]>0);
      if(6<=n&&n<10){
          for(int a=0;a<int(A.size())&&v[a]==0;a++){
              auto rec=[&](auto&& rec,int l,F w)->void{
                 if(l==int(A.size())){
                    F t=coordinates(w,n);
                    if(t[3]%16!=8||t[7]%16)return;
                    assert(!congruences(w,n,4));
                    return;
                 }
                 if(l==a){rec(rec,l+1,w);return;}
                 int d=max(0,(19-v[l])/4);
                 for(int j=0;j<(1<<d);j++){
                     rec(rec,l+1,w);
                     w=residue(w+A[l],16);
                 }
              };
              rec(rec,0,residue(A[a],16));
              A[a]=residue(2*A[a],16);v[a]+=4;
          }
      }
      cut(R);
   }
}
map<array<int,3>,set<uint32_t>> targets2;
void collect(int id,Basis W){
   even(W);
   auto S=Slice(strip(kernel(W,255),2),2,true),V=S;
   V.shrink();
   for(auto a:V.R){
      auto t=coordinates(a,2);
      for(int i:{2,3,6,7})assert(t[i]%32==0);
   }
   set<uint32_t> Z;
   S.each([&](F z){
      auto p=profile(z,2,true);if(!p)return false;
      assert(p->first==286);
      auto t=coordinates(z,2);
      for(int i:{2,3,6,7})assert(gcd(32,t[i])==(i==2?4:i==3?8:16));
      for(auto [i,j]:pairs)assert(congruences(z,2,i^j));
      auto U=Data(2,4).translates(residue(z,4));
      for(int g=0;g<8;g++){
          auto t=sign(2,g)*(one+(1-sign(6,g))*(basis[3]-3*x));
          assert(mul(U[g],power(residue(z,4),23,4),4)==residue(t,4));
      }
      auto y=mul(power(base_m(286,16),95,16),residue(z,16),16);
      auto key=pack4(normal(y,16));tor.targets.insert(key);Z.insert(key);
      return false;
   });
   assert(!Z.empty());
   cout<<"Order "<<id<<" targets "<<Z.size()<<endl;
   int k=0;
   for(auto w:odd_witnesses){
      F z=mul(base_m(w.mask,64),power(generators[7],2*w.b,64),64);
      for(int i=0;i<7;i++)z=mul(z,power(E[i],w.exponents[i],64),64);
      auto t=coordinates(z,2);
      bool ok=true;
      for(auto b:W)if(pairing(b,mul(z,prod(rho,rho),64))%64)ok=false;
      if(ok)for(auto [i,j]:pairs){
         if(gcd(32,t[i])!=(i==2?4:8)||gcd(32,t[j])!=(j==3?8:16))continue;
         auto& group=targets2[{i,j,k}];
         group.insert(Z.begin(),Z.end());
      }
      ++k;
   }
}
using Test=array<F,2>;
vector<Test> forms[stages];
bool zeros[stages];
void init(int l,int i,int j,Witness w){
   auto& t=step[l];int p=t.p;
   t.setup(w.mask);F A=t.eval(t.base[w.b],w.exponents);
   t.setup(286);
   int d=p==3?1:p==5?4:0;
   int a=(w.mask&(p==3?1:2))?d:0,b=d==4?4:0;
   auto exponent=[](int f,int h){return int(f&&!(f&h));};
   int f=exponent(b,i)+exponent(a,j),g=exponent(b,j)+exponent(a,i);
   int x=A[j^a],y=A[i^a];
   bool zi=(b&&!a)+exponent(a,i)>exponent(b,i)||y==0;
   bool zj=(b&&!a)+exponent(a,j)>exponent(b,j)||x==0;
   zeros[l]=zi||zj;
   forms[l].clear();
   for(auto h:t.shifts){
      auto v=t.eval(one,h);Test r{};
      for(int k=0;k<8;k++){
          auto coeff=[&](int u){int s=k^u^b;return gcd_sf[k][s]*v[s]%p;};
          int m=coeff(i),n=coeff(j);
          if(zi||zj){
             r[0][k]=zi?m:0;r[1][k]=zj?n:0;
          }else r[0][k]=((f<=g?m*x:0)-(g<=f?n*y:0))%p;
      }
      forms[l].push_back(r);
   }
}
ll passed[stages];
void visit(int l,E7 a,int b){
   assert(l<stages);
   const auto& t=step[l];
   F u=t.eval(t.base[b],a);
   for(int j=0;j<int(t.shifts.size());j++){
       auto& r=forms[l][j];
       int v=0;for(int k=0;k<8;k++)v+=u[k]*r[0][k];
       if(v%t.p)continue;
       if(zeros[l]){
           int w=0;for(int k=0;k<8;k++)w+=u[k]*r[1][k];
           if(w%t.p)continue;
       }
       passed[l]++;
       E7 c;for(int k=0;k<7;k++)c[k]=a[k]+t.shifts[j][k];
       visit(l+1,c,b);
   }
}
void check(){
   prepare();C.init();normalizer=prod(generators[4],generators[4]);
   start();identities();
   for(int i=0;i<8;i++)for(int j=0;j<8;j++)gcd_sf[i][j]=gcd(sf[i],sf[j]);
   for(int l=0;l<stages;l++)step[l].init(primes[l],l?step[l-1].q:period0);
   assert(primes[stages-1].p==2521);
   for(int k=0;k<7;k++){
      assert(slope_period%step[stages-1].q[k]==0);
      assert(normal(power(E[k],slope_period,64),64)==one);
   }
   set<Basis> W;for(auto& A:orders(2))W.insert(orbit_order(A));
   assert(W.size()==1433);
   for(int i:indices)collect(i,*next(W.begin(),i-1));
   tor.run();
   for(auto& [z,Y]:targets2){
       auto [i,j,k]=z;
       for(int l=0;l<stages;l++)init(l,i,j,odd_witnesses[k]);
       fill(passed,passed+stages,0);
       for(auto h:Y)for(auto [a,b]:tor.by.at(h))visit(0,a,b);
       cout<<"Modes "<<i<<","<<j<<" witness "<<k<<" targets "<<Y.size()<<" lifts";
       for(auto v:passed)cout<<" "<<v;
       cout<<endl;
   }
}
}
#ifndef OCTMULTISLOPE_INCLUDE
int main(){slopes120::check();}
#endif
