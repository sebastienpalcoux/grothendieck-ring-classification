#define OCT60_FURTHER
#include "oct60gram.cc"

namespace pack {
using gg::Ga;
using gg::Gs;
using gg::D5;
using gg::dd;
using gg::Orbit;
using gg::Coord;
using low::Row;
Basis order(int a,int b){
 return {one,F{0,4,0,12,0,4,0,8},F{0,0,2,0,0,8*a,6},F{0,0,0,16,0,8},
         F{0,0,0,0,4,8*b,4},mon(5,16),mon(6,8),mon(7,16)};
}
int eta(int g){return (g&2)?-1:1;}
bool divisible(F a,int d){
   for(int x:a)if(rem(x,d))return false;
   return true;
}
const Basis L={
  F{4,0,0,0,8,0,8}, F{0,1,0,3,0,1},F{0,0,8,0,0,0,8},
  mon(3,8),F{0,0,0,0,16,0,16},mon(5,2),mon(6,32),mon(7,4)};
// A local lift at precision n must satisfy Tr(q H) = 0 mod 2^(n+1).
void coset(const Basis& H,bool first){
   if(first){
     assert(index2(L)==20);
     for(auto a:L)assert(test(H,a,64));
   }
   assert(index2(H)==20&&degree(H)==1);
   int count=0;
   for(auto [i,z]:U){
      if((i>>8)&1)continue;
      while(residue(z)!=one)z=z*generator;
      auto check=[&](auto&self,F a,int n)->void{
         if(!test(H,a,2<<n))return;
         if(n==5){
            assert(i==1791);
            count++;
            if(first){
               assert(rem(a[0],8)==4);
               F b=a-expand(a,G[4]);
               assert(divisible(b+expand(b,G[1])-16*one,32));
            }
            return;
         }
         for(F b:lifts[n])self(self,a*b,n+1);
      };
      check(check,z,1);
   }
   assert(count>0);cout<<count<<" ";
}
Ga quot(Ga a,Ga b,int m=128){
   Ga t=a*b.inv();
   int d=b.norm();assert(d);
   int k=d&-d;
   assert(t.zero(k));
   return (Ga{t.a/k,t.b/k}*rem(invodd(d/k),m)).red(m);
}
Gs row(Row R){
   Gs c;
   for(int g=0;g<8;g++){
      Ga t{64,0};
      for(int i=0;i<5;i++)t=t+(i<2?Ga{R[i],0}:Ga{0,R[i]})*gg::four(i+1,g);
      assert(t.zero(8));
      c[g]={t.a/8,t.b/8};
   }
   return c;
}
Gs translate(Gs c,int g){
   Gs t;
   for(int i=0;i<8;i++)t[i]=c[dd[i][g]];
   return t;
}
// Scalar difference for the two possible common periods.
void scalar(const Gs& c){
   for(int h:{4,5}){
      for(int j=-1;j<8;j++){
          F w=(j<0?L[0]+L[1]:(j<2?2:1)*L[j]);
          F r{},u{};
          for(int g=0;g<8;g++){
             Ga v=(Ga{1,0}-quot(c[dd[g][h]],c[g]));
             F a=expand(w,G[g]);r=r+v.a*a;u=u+v.b*a;
          }
          assert(divisible(2*u,128));
          assert(divisible(r+s*u-(j<0?64:0)*one,128));
      }
   }
}
// Second parity at w=(I+W)/2, output 0, using the three induction labels
// tau, sigma, sigma*tau. Keep the real and imaginary parts modulo 256.
using Sig=Vec<6>;
void add(Sig& f,int j,Ga x) {
   f[2*j-2]=rem(f[2*j-2]+x.a,256);
   f[2*j-1]=rem(f[2*j-1]+x.b,256);
}
Sig target(const Gs& c,const Gs& b,int v) {
   Sig f{};
   for(int g=0;g<8;g++)for(int j=1;j<=3;j++){
      Ga t=quot(c[dd[g][j]],c[g],256);
      add(f,j,b[g]*t*(1+v*eta(g))-c[g]*(t*t).red(256));
   }
   return f;
}
struct OrderTest{
 int a;
 Basis H;
 set<Sig> targets[2];
 OrderTest(int j):a(j),H(order(j,j)){
     assert(contains(H,2*phi-one));
     for(int i=0;i<8;i++)assert(contains(H,mon(i,32)));
     coset(H,!a);
 }
 void coarse(){
   auto e=low::equations(H);
   Vec<3> count{};
   Row lo={-32,-32,-32,-32,-32}, hi={64,64,32,32,32};
   low::enumerate(e,lo,hi,nullptr,[&](const Row& R){
     if(!low::vacuum(R,20)||R[1]==64)return;
     Row l,t;
     for(int i=0;i<2;i++){l[i]=2*max(R[i],-2*R[i])-64;t[i]=64;}
     for(int i=2;i<5;i++){t[i]=64-2*abs(R[i]);l[i]=-t[i];}
     bool use=false;
     Gs c=row(R);
     low::enumerate(e,l,t,&R,[&](const Row& V){
       count[0]++;
       if(!a&&(R[0]==-32||R[0]==64||V[0]==-64)){count[1]++;return;}
       assert(R[1]==0&&abs(V[1])==64);
       assert(abs(R[3])==8||abs(R[3])==24);
       if(!a){
          assert(R[0]==0||R[0]==32);
          assert(V[0]==0||V[0]==64);
       }
       else{
          assert(R[0]==-16||R[0]==16||R[0]==48);
          assert(V[0]>=-32);
       }
       int v=V[1]/64;
       targets[v<0].insert(target(c,row(V),v));
       use=true;
     });
     if(!use)return;
     for(Ga b:c)assert(b.a%4==0&&(b.b&1));
     if(!a)scalar(c);
     count[2]++;
   });
   for(int j:count)cout<<j<<" ";
   cout<<endl;
 }
};
// Collect orbits which can meet the support of the conductor-five mode.
int k5(Gs w){
   Ga t{};
   for(int i=0;i<8;i++)t=t+w[i]*eta(i);
   assert(!t.b&&t.a%64==0);
   return t.a/64;
}
vector<Orbit> candidates(const Basis&H){
   Rows<7>a;
   for(auto v:H){
      auto u=low::feature(v),w=low::feature(gg::act(2,v));
      for(int i=0;i<8;i++)a.push_back({u[i][0],w[i][0],u[i][1],u[i][2],u[i][3],w[i][3],u[i][4]});
   }
   echelon(a,7,mod);
   vector<Orbit> V;
   Coord x{};
   const D5 maxima={5120,4096,4096,3584,4096};
   for(int m:{1,2,4}){
     auto visit=[&](auto&self,int i)->void{
        if(i<0){
           auto o=gg::orbit(x);
           if(int(o.rows.size())==m&&gg::below(o.cost,maxima)){
              for(auto&w:o.rows)assert(k5(w));
              V.push_back(o);
           }
           return;
        }
        int b=a[i][i],u=0;
        for(int j=i+1;j<7;j++)u-=x[j]*a[i][j];
        u=rem(u,128);
        if(u%b)return;
        int step=max(1,128/b);
        const int id[7]={0,0,1,2,3,3,4};
        int top=maxima[id[i]]/m;
        // The sign on the stabilizer must agree with eta.
        if(m==1&&i!=2)top=0;
        if(m==2&&(id[i]==0||id[i]==3))top=0;
        if(i==0||i==4)top-=x[i+1]*x[i+1];
        int l=0;while((l+1)*(l+1)<=top)l++;
        for(x[i]=-l+rem(u/b+l,step);x[i]<=l;x[i]+=step){
           if(i==2&&(!x[i]||x[i]%32))continue;
           self(self,i-1);
        }
     };
     visit(visit,6);
   }
   return V;
}
struct Packet {
   int fixed=3;
   Sig parity{};
   bool full=true;
   Packet(const vector<Gs>& rows) {
      int cost=0;
      for(auto& z:rows){
         for(int h:{4,5})if((z[h]-z[0]).norm())fixed&=~(1<<(h-4));
         int k=k5(z);
         for(int j=1;j<=3;j++){
            Ga t=quot(z[j],z[0],256);
            add(parity,j,z[0]*(t*t).red(256)*k);
         }
         auto u=z[0]+z[1]-z[4]-z[5];
         if(u.b||u.a%64)full=false;
         cost+=u.norm();
      }
      full&=cost==2*64*64;
   }
};
vector<Packet> packets(const vector<Orbit>& V,D5 limits){
   vector<Packet> A;vector<Gs> rows;
   auto visit=[&](auto&self,int j,D5 cap)->void{
       if(!cap[1]){A.emplace_back(rows);return;}
       for(int i=j;i<int(V.size());i++)if(gg::below(V[i].cost,cap)){
          int n=rows.size();
          rows.insert(rows.end(),V[i].rows.begin(),V[i].rows.end());
          self(self,i,gg::minus5(cap,V[i].cost));
          rows.resize(n);
       }
   };
   visit(visit,0,limits);
   return A;
}
void check(const OrderTest& o,int v){
   auto V=candidates(o.H);
   D5 c=v==1?D5{o.a?5120:4096,4096,2048,2048,2048}:D5{o.a?3072:2048,4096,4096,3584,4096};
   auto A=packets(V,c);
   auto& S=o.targets[v<0];
   int count=0,total=0;
   for(auto& J:A)for(auto& H:A){
      if(!o.a&&(J.fixed&H.fixed))continue;
      total++;
      Sig sum;
      for(int i=0;i<6;i++)sum[i]=rem(J.parity[i]+H.parity[i],256);
      if(!S.count(sum))continue;
      assert(!o.a&&v==1&&J.full);
      count++;
   }
   cout<<V.size()<<" "<<A.size()<<" "<<S.size()<<" "<<total<<" "<<count<<endl;

}
}
#ifndef OCT60_PACK_EXTRA
int main(){
  for(int j=0;j<7;j++)for(int& a:fu[j])cin>>a;
  for(int j=0;j<10;j++){
     int k;cin>>k;
     for(int& a:U[k])cin>>a;
  }
  assert(cin&&U.size()==10);
  setup();gg::field();
  for(int i=0;i<8;i++)for(int j=0;j<8;j++)gg::dd[i][j]=gg::diff(i,j);
  for(int j=0;j<=1;j++){
     pack::OrderTest o(j);
     o.coarse();
     for(int v:{1,-1})pack::check(o,v);
  }
}
#endif
