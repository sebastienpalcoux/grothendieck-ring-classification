// Regular groups after the first split at valuation seven.
// C++17, assertions enabled. Supply split projections, signed lifts
// and alternative flags of octmultipairsieve, and the output path.
#define OCTMULTIDUAL_INCLUDE
#include "octmultidual.cc"
namespace pairorbit120 {
using namespace mirror120;

struct Eval{
 int mask=0;
 F d[8];
 // Tr_H of each shifted product. Test at modulus 16 or 32.
 void trsum(const F&x,int r){
    auto w=radical(x);
    // Relative trace has radical coefficients w[0],w[k].
    if(w[0]%r)mask&=~3;
    if(w[2]%r)mask&=~1;
    if(w[3]%r)mask&=~2;
    if((w[0]-w[1])%r||(2*w[1])%r)mask&=~4;
 }
 int evaluate(F z){
    mask=7;F v=power(z,95,16);
    for(int i=1;i<=7&&mask;i++){
      d[i]=times2(v,act(i,z),16)-sign(i,4)*::one;
      trsum(d[i],16);
      for(int j=i;j>=1&&mask;j--){
        int q=i==j?32:16;trsum(times2(d[i],d[j],q),q);
      }
    }
    return mask;
 }
};
int bit(int h){return h==3?1:h==9?2:4;}
constexpr int at[]={0,2,4,6,1,3,5,7};
struct Candidate{
 F z; int m,sign; bool lead;
};
using Target=array<int,2>;
struct Universe{
 vector<Candidate> items;
 map<array<int,4>,vector<int>> bank;
 int counts[8]{};
 void add(F z,int mask){
  if(!six120::C.good(z,0,false))return;
  auto p=second120::profile(z,0,false);assert(p);
  int k=dual120::signature(z,0);
  bool lead=leading2(p->first,p->second);
  int id=int(items.size());
  items.push_back({z,p->first,k,lead});
  auto u=radical(z);
  for(int h:{3,9,10})if(mask&bit(h)){
    auto[i,j]=labels(h);
    for(int n=0;n<=3;n++){
       int x=rem2(u[at[i]]*(1<<n),16),y=rem2(u[at[j]]*(1<<n),16);
       // These conditions are checked on the induction targets.
       if(h!=3&&(x%8||y!=8))continue;
       if(h==3&&((x%4)||(y-x)%8))continue;
       bank[{h,n,x,y}].push_back(id);
    }
  }
 }
 Universe(){
   // One normalization of each trace-zero unit of residue one
   // modulo eight. Next lift the successful masks to sixteen.
   for(int i=0;i<131072;i++){
      F z{};int t=i;
      for(int j:{1,2,3,5,6}){z[j]=t&7;t>>=3;}
      z[7]=2*t+((z[5]+z[6])&1);
      z[0]=rem2(1-z[1]-z[2]-z[3],8);
      z[4]=rem2(-2*(z[0]+2*z[2]+z[6]),8);
      assert(res(z)==1&&tr(z)%8==0);
      int m=Eval().evaluate(z);counts[m]++;
      if(!m)continue;
      for(int l=0;l<64;l++){
        F y=z;int b=l;
        for(int j:{1,2,3,5,6,7}){y[j]+=8*(b&1);b>>=1;}
        y[0]=rem2(1-y[1]-y[2]-y[3],16);
        y[4]=rem2(-2*(y[0]+2*y[2]+y[6]),16);
        add(y,m);
      }
   }
   cout<<"Universal";for(int k:counts)cout<<" "<<k;cout<<" "<<items.size()<<endl;
 }
};
struct Box{
 const Universe&u;int h,i,j,m=-1;set<Target> target;
 Basis W;
 int ans[4]={-1,-1,-1,-1};
 Box(const Universe&u,const Basis&E,int h):u(u),h(h),W(doubled(E)){
   tie(i,j)=labels(h);
   // Target for the single and product sums: four times chi_4.
   auto ref=dual120::record(2*phi-::one,i,j,8,0,true);
   induction(W).each([&](F z){
    if(!six120::C.good(z,0,true))return false;
    auto r=dual120::record(z,i,j,8,0,true);
    assert(ref.m==r.m);
    auto p=second120::profile(z,0,true);assert(p);
    assert(m<0||m==p->first);m=p->first;
    for(int d=1;d<16;d+=2){
      int x=r.x*d%64/4,y=r.y*d%64/4;
      if(h!=3)assert(!(x%8)&&y==8);else assert(!(x%4)&&!((y-x)%8));
      target.insert({x,y});
    }
    return false;
   });
   assert(!target.empty());
 }
 int signatures(int n){
    assert(n>=0&&n<4);
    int&v=ans[n];if(v>=0)return v;
    v=0;
    // Membership in the section divided by 2^n, modulo sixteen.
    auto R=kernel(W,254);
    for(int k=0;k<4*n;k++)cut(R);
    Lattice L(16);
    auto t=residue(half(power(rho,4,32)),16),d=power(t,n,16);
    assert(res(d)==1);
    for(auto r:R)L.add(times2(r,d,16));
    for(auto xy:target){
      auto it=u.bank.find({h,n,xy[0],xy[1]});if(it==u.bank.end())continue;
      for(int s:it->second){
        auto&c=u.items[s];
        if(!m){
          if(i==2&&!c.lead)continue;
          if((i==3||j==3)&&(c.m&2))continue;
        }
        if(!L.contains(c.z))continue;
        assert(c.sign);
        if(c.sign!=i&&c.sign!=j)v|=1<<c.sign;
      }
    }
    return v;
 }
};
void run(const char*prefix,const char*src,const char*bits,const char*dest){
    low120::init();
    second120::normalizer=prod(global120::generators[4],global120::generators[4]);
    Universe u;auto L=catalog(prefix);
    ifstream f(src,ios::binary),g(bits,ios::binary);
    ofstream out(dest);assert(f&&g&&out);
    map<pair<Basis,int>,Box> bank;
    map<int,int> seen;
    Signed a;int n=0;
    while(a.read(f)){
        int t=g.get();assert(t>0&&t<64);++n;
        int s=t&30;
        if(!s)continue;
        auto&r=L.at(a.pos-1);int h=pairmask(r);
        assert(h==3||h==9||h==10);
        auto&k=bank.try_emplace({r.E,h},u,r.E,h).first->second;
        seen[a.pos]|=s;
        for(int i=0;i<4;i++)if(s>>(i+1)&1)k.signatures(i);
    }
    assert(f.eof()&&g.get()==-1&&n==372390);
    for(auto [p,s]:seen){
        auto&r=L.at(p-1);
        auto&b=bank.at({r.E,pairmask(r)});
        out<<p;
        for(int i=0;i<4;i++)out<<" "<<((s>>(i+1)&1)?b.signatures(i):0);
        out<<"\n";
    }
    out.close();assert(out);
    cout<<"Orbit "<<bank.size()<<" "<<seen.size()<<endl;
}
}
#ifndef OCTMULTIPAIRORBIT_INCLUDE
int main(int argc,char**argv){
    assert(argc==5);
    pairorbit120::run(argv[1],argv[2],argv[3],argv[4]);
}
#endif
