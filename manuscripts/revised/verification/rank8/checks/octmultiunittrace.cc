// C++17, assertions enabled.  Trace-zero d-numbers at conductor 120.
#include "verification.hpp"
#include <memory>
#define OCTMULTISECOND_INCLUDE
#include "octmultisecond.cc"
namespace unittrace120 {
using namespace second120;
using E7=array<int,7>;
constexpr E7 period0={8,16,8,12,4,16,8};
constexpr int sf[8]={1,3,2,6,5,15,10,30};
constexpr int ee[7][3]={{2,1,1},{1,1,1},{5,2,1},{1,1,2},{4,1,1},{3,1,1},{11,2,1}};
F E[7];
void start(){
    F R[8];R[0]=one;R[1]=generators[2];R[2]=basis[3]-3*x;R[4]=-1*generators[3];
    for(int i:{3,5,6,7})R[i]=prod(R[lowbit(i)],R[i^lowbit(i)]);
    for(int i=0;i<7;i++){
        E[i]=ee[i][0]*one+ee[i][1]*R[i+1];
        if(ee[i][2]==2)E[i]=half(E[i]);
        assert(normal(power(E[i],period0[i],16),16)==one);
    }
}
// Check the seven unit identities from the proof, up to sign.
void identities(){
    F u[8]{},e[8]{};
    for(int i=1;i<=7;i++)u[i]=generators[i+3],e[i]=E[i-1];
    auto square=[](F a){return prod(a,a);};
    auto identity=[](F a,F b){assert(a==b||a==-1*b);};
    identity(prod(u[1],e[4]),one);
    identity(prod(square(u[2]),e[1]),one);
    identity(prod(u[3],e[2]),one);
    identity(prod(square(square(u[4])),prod(prod(square(e[4]),e[1]),square(e[2]))),prod(e[7],e[5]));
    identity(square(prod(u[4],u[5])),e[5]);
    identity(prod(square(u[6]),e[6]),prod(e[2],e[4]));
    identity(prod(square(u[7]),e[3]),one);
}
struct Exponents{
 F powE[7][32],b;
 set<uint32_t> targets;
 map<uint32_t,vector<pair<E7,int>>> by;
 void init(){
   for(int i=0;i<7;i++)for(int j=0;j<period0[i];j++)powE[i][j]=power(E[i],j,16);
   b=power(generators[7],2,16);
 }
 void add(F x,E7 a,int i,int u){
   if(i==7){
       uint32_t t=pack4(normal(x,16));
       if(targets.count(t))by[t].push_back({a,u});
       return;
   }
   int m=(i==3||i==5)?2:1;
   for(a[i]=(m==2?a[1]%2:0);a[i]<period0[i];a[i]+=m)add(mul(x,powE[i][a[i]],16),a,i+1,u);
 }
 void run(){
   init();add(one,{},0,0);add(b,{},0,1);
   assert(by.size()==targets.size());
   for(auto& item:by)assert(item.second.size()==32);
 }
} tor;
F base_m(int m,int p){
 F t=one;
 for(int i=2;i<11;i++)if(m>>(i-2)&1)t=mul(t,generators[i],p);
 return t;
}
using Target=pair<int,uint32_t>;
set<Target> targets;
void register_order(Basis W){
 auto S=Slice(strip(kernel(W,254),2),2);
 S.each([&](F z){
    if(!C.good(z,2,false))return false;
    auto p=profile(z,2,false);assert(p);
    int m=p->first;
    F u=power(base_m(m,16),95,16);
    auto y=pack4(normal(mul(u,residue(z,16),16),16));
    tor.targets.insert(y);targets.insert({m,y});return false;
 });
}
struct Prime {
 int p;
 E7 period;
};
const Prime primes[]={
{7,{4,6,4,8,3,8,3}},
{3,{3,4,3,4,3,2,3}},
{11,{5,12,3,10,5,12,2}},
{241,{15,40,60,120,60,30,4}},
{31,{16,30,16,30,4,30,16}},
{5,{3,3,2,5,5,5,5}},
{29,{15,5,14,14,15,15,7}},
{41,{7,10,21,20,21,20,21}},
{13,{6,7,7,7,7,6,6}},
{71,{7,70,35,70,5,70,35}},
{3361,{21,105,60,1680,15,1680,280}},
{19,{5,20,9,18,10,4,9}},
{2521,{14,315,315,60,70,1260,630}},
{17,{9,8,9,9,8,9,8}},
{1009,{252,72,42,126,63,504,63}},
{20161,{120,10080,5040,10080,5040,1260,5040}},
{2689,{336,672,336,448,672,1344,56}},
{13441,{3360,1120,3360,6720,672,64,1120}},
{26881,{1344,6720,6720,3360,560,560,6720}},
{127,{64,126,64,128,63,128,63}},
{769,{96,384,64,96,192,384,32}},
{23041,{720,5760,80,5760,5760,1440,5760}},
{7681,{1920,256,320,3840,384,480,48}},
{15361,{768,3840,1280,3840,1920,768,1280}},

};
constexpr int L=sizeof(primes)/sizeof(Prime);
int gcd_sf[8][8];
struct Step {
 int p;
 E7 r,q;
 vector<array<int,2>> e[7];
 vector<E7> shifts;
 vector<F> tests[2];
 uint64_t leaves=0;
 F shift(F a,int i,int n) const {
    F b;auto t=e[i][n%r[i]];
    for(int j=0;j<8;j++){
       int h=j^(i+1);
       b[j]=(ll(a[j])*t[0]+ll(a[h])*t[1]*gcd_sf[h][i+1])%p;
    }
    return b;
 }
 F eval(F a,E7 n) const {
    for(int i=0;i<7;i++)if(n[i]%r[i])a=shift(a,i,n[i]);
    return a;
 }
 void rec(int j,E7 n,E7 old){
   if(j<7){
      for(n[j]=0;n[j]<q[j];n[j]+=old[j])rec(j+1,n,old);
      return;
   }
   shifts.push_back(n);F a=eval(one,n);
   for(int h=0;h<2;h++){
      int k=h==0?0:(p==3?1:4); F b;
      for(int i=0;i<8;i++)b[i]=(a[i^k]*gcd_sf[i][i^k])%p;
      tests[h].push_back(b);
   }
 }
 void init(Prime t,E7 old){
   p=t.p;r=t.period;
   assert(p>2&&p<=26881);
   for(int j=2;j*j<=p;j++)assert(p%j);
   for(int i=0;i<7;i++){
     q[i]=lcm(old[i],r[i]);
     int a=1,b=0;
     for(int j=0;j<r[i];j++){
        assert(a||b);e[i].push_back({a,b});
        int u=(a*ee[i][0]+b*ee[i][1]*sf[i+1])%p;
        b=(a*ee[i][1]+b*ee[i][0])%p;a=u;
     }
     assert(!b&&a);
   }
   rec(0,{},old);
 }
 F base[2];
 const F* scan;
 void setup(int m){
   int mask=m;
   if(p==3)mask&=~1;
   if(p==5)mask&=~2;
   F v=prod(rho,rho);
   for(int i=2;i<11;i++)if(mask>>(i-2)&1)v=mododd(prod(v,generators[i]),p);
   scan=tests[mask!=m].data();
   for(int b=0;b<2;b++){
      F w=mododd(radical(v),p);
      for(int l=0;l<8;l++)base[b][eta[l]]=w[l];
      v=mododd(prod(v,prod(generators[7],generators[7])),p);
   }
 }
} step[L];
struct Witness { int mask,b; E7 exponents; };
constexpr int slope_period=40320;
constexpr Witness odd_witnesses[]={
    {270,0,{1,40319,40319,40315,40317,40317,0}},
    {285,0,{4,5,40319,7,40318,40317,1}},
    {285,0,{4,40317,3,40315,2,40317,1}},
    {285,0,{40318,5,1,40315,40318,1,1}},
    {287,0,{40319,5,3,7,3,40317,40319}},
};
int current;
set<F> allowed;
long long count64=0;
void search(int j,E7 a,int b){
   if(j==L){
      F z=mul(base_m(current,64),power(generators[7],2*b,64),64);
      for(int i=0;i<7;i++)z=mul(z,power(E[i],a[i],64),64);
      if(tr(mul(z,prod(rho,rho),64))%64)return;
      E7 reduced=a;for(auto& u:reduced)u%=slope_period;
      bool listed=false;
      for(auto v:odd_witnesses)
         if(v.mask==current && v.b==b && v.exponents==reduced)listed=true;
      assert(listed);
      ++count64;
      for(int g=0;g<8;g++){
         F v=half(prod(act(g,rho),invrho));
         allowed.insert(normal(mul(prod(v,v),act(g,z),64),64));
      }
      return;
   }
   auto& S=step[j];auto p=S.p;
   F u=S.eval(S.base[b],a);
   for(int i=0;i<int(S.shifts.size());i++){
      auto&v=S.scan[i];
      ll d=0;
      for(int h=0;h<8;h++)d+=u[h]*v[h];
      if(d%p)continue;
      ++S.leaves;E7 y;
      for(int k=0;k<7;k++)y[k]=a[k]+S.shifts[i][k];
      search(j+1,y,b);
   }
}
void trace_sieve(){
 for(int i=0;i<8;i++)for(int j=0;j<8;j++)gcd_sf[i][j]=gcd(sf[i],sf[j]);
 for(int j=0;j<L;j++)step[j].init(primes[j],j?step[j-1].q:period0);
 for(int i=0;i<7;i++)assert(normal(power(E[i],step[L-1].q[i],64),64)==one);
 int m0=-1;set<uint32_t> all;
 for(auto& t:targets){
    auto [m,key]=t;F b{};
    for(int i=0;i<8;i++)b[i]=key>>(i*4)&15;
    F z=normal(mul(b,base_m(m,16),16),16);
    uint32_t canonical=pack4(z);
    for(int g=1;g<8;g++){
       F s=half(prod(act(g,rho),invrho));
       F v=normal(mul(act(g,z),prod(s,s),16),16);
       canonical=min(canonical,pack4(v));
    }
    if(!all.insert(canonical).second)continue;
    if(m0!=m){
       m0=m;
       for(auto& s:step)s.setup(m);
    }
    current=m;
    for(auto& [a,c]:tor.by.at(key))search(0,a,c);
 }
 cout<<"Projective classes "<<targets.size()<<", up to G "<<all.size()<<endl;
 for(auto& s:step)cout<<s.p<<" "<<s.leaves<<endl;
 cout<<"After 64 "<<count64<<", distinct with translates "<<allowed.size()<<endl;
 assert(targets.size()==1664&&all.size()==256);
 assert(count64==10 && allowed.size()==32);
 for(auto z:allowed){
    set<F> orbit;
    for(int g=0;g<8;g++){
       F r=half(prod(act(g,rho),invrho));
       F y=normal(mul(prod(r,r),act(g,z),64),64);
       assert(allowed.count(y));
       orbit.insert(y);
    }
    assert(orbit.size()==8);
 }
}
struct Ending:Solver<full_count>{
  void rows(Support s,vector<F> R){
    if(s.d==1)return small(s,R[0]);
    for(int n=0;n<2*(six120::M-2+s.g);n++){
      Slice T(R,n);
      if(!T.empty){
         if(n==2){
            Slice U=T;
            for(int i=0;i<int(U.R.size());i++)while(U.v[i]<24){
               U.R[i]=residue(2*U.R[i],P);U.v[i]+=4;
            }
            auto rec=[&](auto&& rec,int i,F z)->void{
               if(i==int(T.R.size())){
                  if(allowed.count(normal(z,64)))mahler(U.R,U.v,z,n,s.g,0,4*(six120::M-2+s.g)-2*n);
                  return;
               }
               int e=max(0,(27-T.v[i])/4);
               for(int a=0;a<(1<<e);a++){
                  rec(rec,i+1,z);z=residue(z+T.R[i],P);
               }
            };
            rec(rec,0,T.x);
         }
         else if(s.d<=4&&n<=6)exact(T,n,s.g,false);
         else split(T.R,T.v,T.x,n,s.g,0,4*(six120::M-2+s.g)-2*n);
      }
      cut(R);
    }
  }
  bool ok(Basis W){
    exact(Slice(strip(kernel(W,255),2),2,true),2,0,true);
    for(auto s:supports())rows(s,kernel(W,s.mask));
    return B.solve(ref,false);
  }
};
void check(){
    prepare();C.init();powers.init();cosets.init();
    normalizer=prod(generators[4],generators[4]);
    start();identities();
    // These indices are read from the nonzero class lines of octmultisecond.
    const set<int> ids={217,225,233,241,742,744,745,746,755,757,768,770,779,780,849,850,853,854,857,858,861,862,1095,1103,1120,1123,1144,1145,1146,1147,1148,1149,1150,1151,1154,1159,1194,1195,1196,1197};
    auto O=orders(2);set<Basis> W;
    for(auto& A:O)W.insert(orbit_order(A));
    assert(O.size()==1781&&W.size()==1433);
    for(int i:ids){
       auto w=*next(W.begin(),i-1);
       assert(!parity_possible(kernel(w,255),2));
       register_order(w);
    }
    tor.run();trace_sieve();
    set<int> first,second;
    for(int i:ids){
       auto w=*next(W.begin(),i-1);int n=0;
       for(auto z:allowed){
          auto x=mul(z,prod(rho,rho),64);
          bool ok=true;
          for(auto b:w)if(tr(mul(x,b,64))%64)ok=false;
          n+=ok;
       }
       if(!n)continue;
       assert(n==8);first.insert(i);
       bool keep=Ending().ok(w);
       cout<<"Order "<<i<<" retained "<<keep<<endl;
       if(keep)second.insert(i);
    }
    assert(first.size()==12);
    assert((second==set<int>{225,241,1120,1145,1147,1149,1151,1195,1197}));
}
}
#ifndef OCTMULTIUNITTRACE_INCLUDE
int main(){unittrace120::check();}
#endif
