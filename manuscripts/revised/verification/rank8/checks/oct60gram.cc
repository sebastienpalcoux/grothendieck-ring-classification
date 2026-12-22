#define OCT60_MORE
#include "oct60low.cc"

namespace gg {
constexpr int P=8192,M=P*512;
using Z=Vec<31>;
using W=Vec<6>;
using Eq=Rows<31>;
constexpr int T=5,N=10,B=15,R=20,V=25,X=30; // L t N M R V 1
// Full precision ring for the mod 512 tests.
F prod(const F&a,const F&b) {
  ll d[15]={};
  for(int i=0;i<8;i++)for(int j=0;j<8;j++)d[i+j]+=ll(a[i])*b[j];
  for(int i=14;i>=8;i--){
     int t=rem(d[i],M);
     d[i-8]-=t;d[i-6]+=8*t;d[i-4]-=14*t;d[i-2]+=7*t;
  }
  F out;for(int i=0;i<8;i++)out[i]=rem(d[i],M);return out;
}
F add(F a,int c,const F&b) {
  for(int i=0;i<8;i++)a[i]=rem(a[i]+ll(c)*b[i],M);
  return a;
}
int trace(F a) {
  ll t=0;for(int j=0;j<8;j++)t+=ll(a[j])*tr[j];return rem(t,M);
}
Basis gal[8];
void field(){
   // Chebyshev polynomials at 1,31,37,7,49,19,13,43.
   F c[60];c[0]=2*one;c[1]=x;
   for(int i=2;i<60;i++)c[i]=add(prod(x,c[i-1]),-1,c[i-2]);
   const F ex={1,31,37,7,49,19,13,43};
   for(int i=0;i<8;i++){
      F v=one;
      for(int j=0;j<8;j++){gal[i][j]=v;G[i][j]=1*v;v=prod(v,c[ex[i]]);}
   }
}
F act(int g,const F& a){
   F v{};
   for(int j=0;j<8;j++)v=add(v,a[j],gal[g][j]);
   return v;
}
using Fourier=array<F,6>;
Fourier split(F a) {
   Fourier u{};
   for(int j=0;j<4;j++)for(int h=0;h<2;h++){
       F b=act(2*j+h,a);
       for(int d=0;d<6;d++){
          int e=(d>2&&h)?-1:1;
          int c=d%3; if(c==1)e*=j==0?2:(j==2?-2:0);
          if(c==2&&j%2)e=-e;
          u[d]=add(u[d],e,b);
       }
   }
   return u;
}
using Form=Vec<31>;
// Vacuum checks, using the existing integral basis in low::feature.
int entry(int i,int d) {
   if(d==5)return X;
   if(i==0)return R+d;
   if(i==1)return V+d;
   if(i==2)return d<2?N+d:B+d;
   return d<2?B+d:N+d;
}
int coeff(int i,int d) {
   if(i==3&&d==5)return 0;
   return i==3&&d>=2?-1:1;
}
using Triple=array<F,3>;
void vac(Eq& a,Triple u){
  int A[4][4][3]={
       {{8,0,0}},{{0,-4,0},{4,0,0}},{{0,0,-2},{0,-2,0},{4,0,0}},
       {{0,0,-2},{0,2,0},{},{4,0,0}}};
  auto t=low::feature(u[0]), q=low::feature(u[1]),qq=low::feature(u[2]);
  low::Feature ff[3]={t,q,qq};
  for(int j=0;j<8;j++)for(int i=0;i<4;i++){
     Z out{};
     for(int l=0;l<4;l++)for(int b=0;b<3;b++)if(A[i][l][b])
     for(int d=0;d<6;d++)out[entry(l,d)]+=16*A[i][l][b]*coeff(l,d)*ff[b][j][d];
     a.push_back(out);
  }
}
struct BasisTerm { int scalar,kind,power; };
const BasisTerm U[4][3]={
  {{4,0,0}},{{2,1,0},{-2,0,1}},
  {{2,2,0},{-1,0,2},{-1,1,1}},{{2,3,0},{-1,0,2},{1,1,1}}};
using Bil=array<array<W,3>,3>;
// P_1. Use four times the inner product on a unit mode.
void layer(Z& q,int c,int i,int j,int d){
   if(i>j)swap(i,j);
   if(d<0){if(j!=3)q[X]+=4*c;return;}
   int& l=q[d], &t=q[T+d], &r=q[R+d], &v=q[V+d], &n=q[N+d];
   bool even=d<2;
   if(i==0&&j==0){if(even){t+=2*c;r+=2*c;}else t+=c;}
   if(i==0&&j==1&&even)r+=4*c;
   if(i==0&&j==(even?2:3))r+=4*c;
   if(i==1&&j==1){if(even){t+=8*c;v-=4*c;}else{t+=4*c;n+=4*c;}}
   if(i==1&&j==(even?2:3))v+=(even?4:-4)*c;
   if(i>1&&i==j){
      if(i==(even?3:2))l+=4*c;
      else if(even){t+=16*c;v-=8*c;n-=4*c;}
      else {t+=8*c;n+=4*c;}
   }
}
void put(Eq& a,Bil& b){
  for(int i=0;i<4;i++)for(int j=i;j<4;j++){
     Z out{};
     for(auto t:U[i])if(t.scalar)for(auto u:U[j])if(u.scalar)
       for(int d=0;d<=5;d++)
          layer(out,rem(t.scalar*u.scalar*b[t.power][u.power][d],M),t.kind,u.kind,d-1);
     a.push_back(out);
  }
  const W& hh=b[0][0],&hq=b[0][1],&qh=b[1][0],&qq=b[1][1];
  // T=-1, Gram of C and (B-CQ)/2.
  for(int m=0;m<3;m++){
     Z out{};
     for(int d=0;d<5;d++){
        int h=hh[d+1],u=hq[d+1],v=qh[d+1],w=qq[d+1];
        int gs=m==0?16*h:(m==1?-8*u:4*w);
        int gb=m==2?4*h:0;
        int gc=m==1?8*h:(m==2?-4*(u+v):0);
        if(d<2){
           out[T+d]+=2*gs+8*gb;out[R+d]-=2*gs;
           out[V+d]-=4*gb;out[N+d]-=4*gb;
        }else{
           out[T+d]+=gs+4*gb;out[R+d]-=4*gc;
        }
     }
     a.push_back(out);
  }
  for(int e:{1,-1}){
    // T=+-i, Gram of C and (B-CQ)/2.
    for(int m=0;m<3;m++){
       Z out{};
       for(int d=0;d<5;d++){
          int h=hh[d+1],u=hq[d+1],w=qq[d+1];
          int gs=m==0?16*h:(m==1?-8*u:4*w),gb=m==2?4*h:0;
          if(d<2){out[T+d]+=2*gs;out[V+d]-=2*gs;}
          else {out[T+d]+=gs;out[R+d]-=2*e*gs;}
          out[d]+=2*gb;out[B+d]-=2*e*gb;
       }
       a.push_back(out);
    }
    for(int m=0;m<2;m++){
       Z out{},tail{};
       for(int d=0;d<5;d++){
          int h=hh[d+1],u=hq[d+1];
          int gs=m==0?16*h:-8*u;
          if(d<2){out[T+d]+=2*gs;out[V+d]-=gs;out[N+d]-=gs;}
          else {out[T+d]+=gs;out[N+d]+=gs;out[V+d]-=e*gs;}
          tail[d]+=gs;tail[B+d]+=e*(d<2?1:-1)*gs;
       }
       a.push_back(out);
       a.push_back(tail);
    }
  }
}
int invodd2(int a){
   assert(a&1);
   int b=1;
   for(int j=0;j<5;j++)b=rem(ll(b)*rem(2-ll(a)*b,M),M);
   return b;
}
void pivot(Eq& a){
 for(auto& r:a)for(int& v:r)v=rem(v,M);
 for(int j=0;j<31;j++){
    int b=M,l=-1;
    for(int i=j;i<int(a.size());i++){
       int v=a[i][j];
       if(v&&(v&-v)<b){l=i;b=v&-v;}
    }
    assert(l>=0);
    swap(a[j],a[l]);int inv=invodd2(a[j][j]/b);
    for(int k=j;k<31;k++)a[j][k]=rem(ll(a[j][k])*inv,M);
    for(int i=0;i<int(a.size());i++)if(i!=j){
       int q=a[i][j]/b;if(!q)continue;
       for(int k=j;k<31;k++)a[i][k]=rem(a[i][k]-ll(q)*a[j][k],M);
    }
 }
 a.resize(31);
}
Eq equations(const Basis& H){
  Eq a;
  Triple u[8];
  Fourier p[8][3];
  for(int j=0;j<8;j++){
     u[j][0]=H[j];
     for(int i=0;i<3;i++){
        if(i)u[j][i]=act(3,prod(u[j][i-1],u[j][i-1]));
        p[j][i]=split(u[j][i]);
     }
     vac(a,u[j]);
  }
  for(int j=0;j<8;j++)for(int g=0;g<8;g++){
      Triple v;
      for(int l=0;l<3;l++)v[l]=act(g,u[j][l]);
      for(int k=0;k<8;k++){
         Bil b{};
         for(int i=0;i<3;i++)for(int l=0;l<3;l++)for(int d=0;d<=5;d++)
             b[i][l][d]=trace(prod(v[l],p[k][i][d]));
         put(a,b);
      }
  }
  for(int d=10;d<31;d++){
     Z z{};z[d]=512*(d==30?1:32);a.push_back(z);
  }
  pivot(a);return a;
}
}

namespace gg {
struct Ga{
 int a=0,b=0;
 Ga inv() const{return {a,-b};}
 Ga operator*(Ga y)const{return {a*y.a-b*y.b,a*y.b+b*y.a};}
 Ga operator*(int y)const{return {a*y,b*y};}
 Ga operator+(Ga y)const{return {a+y.a,b+y.b};}
 Ga operator-(Ga y)const{return {a-y.a,b-y.b};}
 Ga red(int m)const{return {rem(a,m),rem(b,m)};}
 int norm()const{return a*a+b*b;}
 bool zero(int m)const{return !rem(a|b,m);}
};
using Gs=array<Ga,8>;
int diff(int a,int b){return (a-b+2*((b&1)&(~a&1))+8)%8;}
int dd[8][8];
int four(int d,int g){
 int e=(d>=3&&g%2)?-1:1;
 if(d%3==1)e*=g<2?2:(g/2==2?-2:0);
 if(d%3==2&&g/2%2)e=-e;
 return e;
}
Rows<8> testbasis[64];
void setupstable(){
 for(int i=0;i<8;i++)for(int j=0;j<8;j++)dd[i][j]=diff(i,j);
 for(int m=1;m<64;m+=2){
   int piv[8]={};
   for(int c=1;c<6561;c++){
      F w{};int mask=0;
      for(int i=0,k=c;i<8;i++,k/=3){
         w[i]=k%3==2?-1:k%3;if(w[i])mask|=1<<i;
      }
      bool ok=true;
      for(int d=1;d<=5;d++)if(!(m>>d&1)){
         int v=0,u=0;
         for(int i=0;i<8;i++){
            v+=four(d,i)*w[i];u+=four(d,(i+2)%8)*w[i];
         }
         if(v||u)ok=false;
      }
      if(!ok)continue;
      for(int i=0;i<8;i++)if(mask>>i&1){
         if(!piv[i]){piv[i]=mask;testbasis[m].push_back(w);break;}
         mask^=piv[i];
      }
   }
   int size=0;
   for(int d=0;d<=5;d++)if(m>>d&1)size+=d%3==1?2:1;
   assert(int(testbasis[m].size())==size);
 }
}
using Gb=array<Gs,8>;
struct Regular{
 int d,m,ms[3];
 Gs a[3],a0;
 bool setup(const Z& z,int degree){
    d=1<<degree;m=2*d*d;
    for(int k=0;k<3;k++){
       ms[k]=1;
       for(int i=0;i<8;i++){
          Ga v{P,0};
          for(int j=0;j<5;j++){
             Ga b;
             if(k==2)b={z[N+j],z[B+j]};
             else if(j<2)b={z[k?V+j:R+j],0};
             else b={0,z[k?V+j:R+j]};
             if(b.norm()==P*P)ms[k]|=2<<j;
             v=v+b*four(j+1,i);
          }
          int e=8*P/d;
          assert(v.zero(e));a[k][i]={v.a/e,v.b/e};
       }
    }
    for(int i=0;i<8;i++){
       int s=a[0][i].norm();if(s%2==0)return false;
       a0[i]=(a[0][i].inv()*rem(invodd(s),m)).red(m);
    }
    return true;
 }
 Gs actrow(const F& w,int k)const{
   Gs out{};
   for(int i=0;i<8;i++)for(int l=0;l<8;l++)if(w[l])out[i]=out[i]+a[k][dd[l][i]]*w[l];
   return out;
 }
 Gs multrow(Gs u,int k,Gs b)const{
   Gs out{};
   for(int i=0;i<8;i++){
       Ga t=(u[i]*b[i]).red(m);
       for(int j=0;j<8;j++)out[j]=out[j]+t*a[k][dd[i][j]].inv();
   }
   return out;
 }
 int test(const Gs& beta)const{
   Gs square{};
   for(int i=0;i<8;i++)square[i]=(beta[i]*beta[i]).red(m);
   for(int k=1;k<3;k++){
      for(auto& w:testbasis[ms[k]]){
         Gs r=multrow(actrow(w,k),k,beta);
         for(Ga t:r)if(!t.zero(m/2))return k;
      }
      for(auto& w:testbasis[ms[k]&ms[k-1]]){
         auto r=multrow(actrow(w,k),k,beta);
         auto s=multrow(actrow(w,k-1),k-1,square);
         for(int i=0;i<8;i++){
            Ga v=r[i]-s[i];
            if(k==1?!v.zero(m):rem(v.a+v.b,m))return k+2;
         }
      }
   }
   return 0;
 }
 int induction()const{
   for(int j=1;j<8;j++){
      Gs b;
      for(int i=0;i<8;i++)b[i]=(a[0][dd[i][j]]*a0[i]).red(m);
      int t=test(b);if(t)return t;
   }
   return 0;
 }
};
}

namespace gg {
using D5=Vec<5>;
using Coord=Vec<7>;
struct Orbit {
  vector<Gs> rows;
  D5 cost{};
};
bool below(D5 x,D5 y){
  for(int i=0;i<5;i++)if(x[i]>y[i])return false;
  return true;
}
D5 minus5(D5 x,D5 y){for(int i=0;i<5;i++)x[i]-=y[i];return x;}
bool orientation(const Gs& w){
  for(int i=0;i<8;i++){
    if(w[i].a)return w[i].a>0;
    if(w[i].b)return w[i].b>0;
  }
  return false;
}
bool lessrow(const Gs& w,const Gs& v){
  for(int i=0;i<8;i++){
    if(w[i].a!=v[i].a)return w[i].a<v[i].a;
    if(w[i].b!=v[i].b)return w[i].b<v[i].b;
  }
  return false;
}
Orbit orbit(const Coord& x){
  int a=x[0],b=x[1],k=x[2],l=x[3],u=x[4],v=x[5],e=x[6];
  int r[4]={a,b,-a,-b},s[4]={u,v,-u,-v};
  Orbit out;
  Gs w;
  int n=0;
  for(int i=0;i<8;i++){
      int h=i%2?-1:1,q=i/2%2?-1:1;
      Ga t={k*q+2*r[i/2],h*(l+e*q+2*s[i/2])};
      if(!t.zero(4))return {};
      w[i]={t.a/4,t.b/4};
      int y=w[i].norm();
      if(!y||(i&&(y&-y)!=n))return {};
      n=y&-y;
  }
  if(!orientation(w))return {};
  for(int g=0;g<8;g++){
     Gs v;
     for(int i=0;i<8;i++)v[i]=w[dd[i][g]];
     int sign=orientation(v)?1:-1;
     if(sign==-1)for(auto& t:v)t=t*(-1);
     if(lessrow(w,v))return {};
     bool found=false;
     for(auto&q:out.rows)if(!lessrow(v,q)&&!lessrow(q,v))found=true;
     if(!found)out.rows.push_back(v);
  }
  int m=out.rows.size();
  out.cost={a*a+b*b,k*k,l*l,u*u+v*v,e*e};
  for(int& v:out.cost)v*=m;
  return out;
}
vector<Orbit> candidates(const Basis&H,int degree){
   int d=1<<degree;
   Rows<7> a;
   for(auto v:H){
      auto u=low::feature(v),w=low::feature(act(2,v));
      for(int i=0;i<8;i++)a.push_back({u[i][0],w[i][0],u[i][1],u[i][2],u[i][3],w[i][3],u[i][4]});
   }
   echelon(a,7,mod);
   int m=2*d;
   int tot=2*d*d;
   D5 caps;caps.fill(tot);
   vector<Orbit> out;Coord x{};
   auto visit=[&](auto&self,int i)->void{
      if(i<0){
          auto o=orbit(x);
          if(!o.rows.empty()&&below(o.cost,caps))out.push_back(o);
          return;
      }
      int b=a[i][i],u=0;
      for(int j=i+1;j<7;j++)u-=x[j]*a[i][j];
      u=rem(u,m);
      if(u%b)return;
      int step=max(1,m/b);
      int l=0;while((l+1)*(l+1)<=tot)l++;
      for(x[i]=-l+rem(u/b+l,step);x[i]<=l;x[i]+=step)self(self,i-1);
   };
   visit(visit,6);
   return out;
}
struct Shell {
   int type=0;
   D5 cost{};
   vector<const Orbit*> rows;
};
// Squared Fourier coefficients off induction.
array<Shell,7> shells(const Z& z,int d){
   array<Shell,7> out;
   for(int k=0;k<7;k++)out[k].type=k;
   for(int i=0;i<5;i++){
      bool even=i<2;
      int r=z[R+i],v=z[V+i],t=z[T+i],n=z[N+i];
      int u=even?2*t-v:t, h=even?u-n:t+n;
      Vec<7> count={even?2*(t+r):t,even?2*(t-r):t,
                    even?2*(t-v):t-2*r,even?2*(t-v):t+2*r,
                    even?h:h-v,even?h:h+v,4*(P-u-h)};
      for(int j=0;j<7;j++){
         ll y=ll(count[j])*P;
         if(!j)y-=4LL*r*r;
         assert(y>=0);
         int den=2*P*P/(d*d);
         if(y%den){out[0].cost[0]=-1;return out;}
         out[j].cost[i]=int(y/den);
      }
   }
   return out;
}
bool accepts(const Orbit& o,const Regular& w){
   for(auto& row:o.rows){
      Gs b;
      for(int i=0;i<8;i++)b[i]=(row[i]*w.a0[i]).red(w.m);
      if(w.test(b))return false;
   }
   return true;
}
}

namespace gg {
using Residues=Vec<4>;
const F checkW={1,1,1,1,0,0,1,1};
const Vec<3> triple[3]={{2,4,7},{3,3,7},{5,5,6}};
Residues plus4(Residues a,Residues b,int sign=1){
   for(int i=0;i<4;i++)a[i]=rem(a[i]+sign*b[i],512);
   return a;
}
Ga ratio(const Ga& a,const Ga& b){
   int w=b.norm(),z=w&-w;Ga v=a*b.inv();
   assert(w&&v.zero(z));
   int m=rem(invodd(w/z),512);
   return Ga{v.a/z*m,v.b/z*m}.red(512);
}
// Return three local triple products and, when active, one parity test.
Residues contribution(const Gs& c,bool parity,const Gs* v=nullptr){
   Residues out{};
   for(int i=0;i<3;i++){
      auto [a,b,k]=triple[i];
      Ga t=ratio(c[a],c[0])*c[b]*c[k];
      out[i]=rem(2*t.a,512);
   }
   if(parity){
      Ga q=ratio(c[5],c[0]),p=(q*q).red(512),u{},w{};
      for(int i=0;i<8;i++)if(checkW[i]){
         u=u+c[i];if(v)w=w+(*v)[i];
      }
      int n=(p*u*c[4].inv()).a;
      if(v)n-=(q*w*(*v)[4].inv()).a;
      out[3]=rem(n,512);
   }
   return out;
}
using Options=set<Residues>;
struct Term {D5 cost;Residues r;};
Options options(const Shell& s,bool parity){
   vector<Term> terms;
   for(auto o:s.rows){
      Residues a{};
      for(auto& c:o->rows)a=plus4(a,contribution(c,parity));
      terms.push_back({o->cost,a});
   }
   sort(terms.begin(),terms.end(),[](auto&x,auto&y){
      return x.cost==y.cost?x.r<y.r:x.cost<y.cost;
   });
   terms.erase(unique(terms.begin(),terms.end(),[](auto&x,auto&y){
      return x.cost==y.cost&&x.r==y.r;
   }),terms.end());
   Options out;
   auto rec=[&](auto&self,D5 c,Residues t,int j)->void{
      if(c==D5{}){out.insert(t);return;}
      for(int k=j;k<int(terms.size());k++)if(below(terms[k].cost,c))
         self(self,minus5(c,terms[k].cost),plus4(t,terms[k].r),k);
   };
   rec(rec,s.cost,{},0);return out;
}
bool dp(const Regular& w,const array<Shell,7>& s){
   assert(w.d==16);
   bool parity=(w.ms[1]&6)==6;
   Residues target{};
   for(int i=0;i<8;i++){
      Gs c,v;
      for(int j=0;j<8;j++){
         c[j]=w.a[0][dd[i][j]];v[j]=w.a[1][dd[i][j]];
      }
      target=plus4(target,contribution(c,parity,&v),-1);
   }
   vector<Options> all;
   for(auto&t:s)if(t.cost!=D5{}){
      auto a=options(t,parity);
      if(a.empty())return false;
      if(t.type==4||t.type==5)all.push_back(a);
      all.push_back(move(a));
   }
   if(all.empty())return target==Residues{};
   if(all.size()==1)return all[0].count(target);
   while(all.size()>2){
      sort(all.begin(),all.end(),[](const auto& a,const auto& b){return a.size()>b.size();});
      auto a=move(all.back());all.pop_back();
      auto b=move(all.back());all.pop_back();
      Options t;
      for(auto&x:a)for(auto&y:b)t.insert(plus4(x,y));
      all.push_back(move(t));
   }
   for(auto&x:all[0])if(all[1].count(plus4(target,x,-1)))return true;
   return false;
}
}

namespace gg {
typedef Vec<13> Energy;
Energy profile(int f,const Z& z){
   Energy e{f};int i=1;
   for(int k:{5,6,7,8,9,20,21,25,26,12,13,14})e[i++]=z[k];
   return e;
}
set<Energy> killed;
int skip(int f,const Z& z){
   int r=z[R],v=z[V],q=z[V+1],a=z[T+2],u=z[T+3],b=z[T+4];
   int i=abs(z[R+2]),j=abs(z[R+3]),k=abs(z[R+4]);
   if(r==P&&!u)return 1;
   if(r==P&&z[R+1]==0&&abs(q)==P&&2*j==P&&((a==0&&2*k==P)||(b==0&&2*i==P)))return 2;
   if(f==2&&v==P&&z[R+1]==0&&!j&&!z[V+3]){
      if(abs(z[V+2])==P&&2*k==P&&r==P&&abs(q)==P&&u==P)return 3;
      if(abs(z[V+4])==P&&2*i==P){
         if(r==P&&abs(q)==P&&u==P)return 3;
         if(r==P&&q==P&&2*u==P)return 3;
         if(!r&&q==P&&u==P)return 3;
      }
   }
   if(z[R+1]==0&&!j&&!z[V+3]&&min(i,k)==0&&2*max(i,k)==P&&a==P&&b==P&&2*u==P&&z[N+3]==0){
      if(2*z[T]-v==P&&2*z[T+1]-q==P){
         if(v==P&&q==P&&(r==0||2*r==P||r==P))return 4;
         if(v==P&&q==-P&&(2*r==P||r==P))return 4;
         if(!v&&q==P&&2*r==P)return 4;
      }
   }
   auto e=profile(f,z);
   if(killed.count(e))return 5;
   return 0;
}
}

namespace gg {
int minT(int d,int r,int v,int n){
   if(d<2)return max({r,-2*r,v,(n+v+1)/2});
   return max(2*abs(r),abs(v)-n);
}
int through(int d,int t,int v,int n){
   return d<2?4*t-2*v-n:2*t+n;
}
int maxT(int d,int v,int n,int b){
   return d<2?(P+2*v+n-abs(b))/4:(P-n-abs(b))/2;
}
}

namespace gg {
struct Weight {
   ll rhs,even[2][3],odd[3][2];
   void read(){
      cin>>rhs;
      for(auto& w:even)for(auto&u:w)cin>>u;
      for(auto& w:odd)for(auto&u:w)cin>>u;
   }
   bool excludes(const Z& z)const {
     ll y=0;
     for(int j=0;j<5;j++){
        int r=z[R+j],v=z[V+j],t=z[T+j],n=z[N+j];
        if(j<2)y+=even[j][0]*(2*r+t)+2*even[j][1]*(t-r)+3*even[j][2]*(t-v);
        else y+=3*odd[j-2][0]*t+3*odd[j-2][1]*(t+n);
     }
     return y<3*rhs*P;
   }
};
vector<Weight> cuts[3];
using Counts=array<ll,14>;
Counts totals{};
struct Check {
  int f;
  Eq a;
  Basis H;
  vector<Orbit> rows;
  Z z{};
  bool checked=false;
  Check(Basis h,int m):f(m),a(equations(h)),H(h){z[X]=P;}
  bool acceptsrow(int l){
     ll t=0;
     for(int k=l;k<31;k++)t+=ll(a[l][k])*z[k];
     return rem(t,M)==0;
  }
  void finish(){
     totals[4]++;
     int tag=skip(f,z);
     if(tag){totals[4+tag]++;return;}
     Regular w;
     assert(w.setup(z,4));
     if(w.induction()){totals[10]++;return;}
     if(!checked){rows=candidates(H,4);checked=true;}
     auto S=shells(z,16);
     if(S[0].cost[0]<0){totals[11]++;return;}
     for(auto&o:rows){
        bool seen=false;
        for(auto&s:S)if(below(o.cost,s.cost)){
            if(!seen&&!accepts(o,w))break;
            seen=true;s.rows.push_back(&o);
        }
     }
     if(!dp(w,S)){totals[12]++;return;}
     totals[13]++;
     cerr<<"Unresolved local spectrum";
     for(int x:z)cerr<<" "<<x;
     cerr<<"\n";
  }
  void visit(int l){
     if(l==19)totals[1]++;
     if(l==4){
        totals[2]++;
        for(auto& w:cuts[f])if(w.excludes(z))return;
        totals[3]++;
     }
     if(l<0){finish();return;}
     int d=l%5;
     ll u=0;for(int k=l+1;k<31;k++)u-=ll(a[l][k])*z[k];
     int b=a[l][l],t=rem(u,M);
     if(t%b)return;
     int step=M/b;
     int low=-P,hi=P,r=z[R+d],v=z[V+d],n=z[N+d];
     if(l>=B){}else if(l>=N){
        low=d<2?2*(2*max({r,-2*r,v})-v)-P:2*abs(v)-P;
        hi=d<2?P:P-4*abs(r);
        low+=abs(z[B+d]);hi-=abs(z[B+d]);
     }else if(l>=T){
        low=minT(d,r,v,n);hi=maxT(d,v,n,z[B+d]);
     }else{
        low=abs(z[B+d]);hi=P-through(d,z[T+d],v,n);
     }
     for(z[l]=low+rem(t/b-low,step);z[l]<=hi;z[l]+=step){
        if(l>=N&&l<B){
           int x=z[l];if(minT(d,r,v,x)>maxT(d,v,x,z[B+d]))continue;
        }
        visit(l-1);
     }
  }
  void test(){
     for(int l=30;l>=20;l--)if(!acceptsrow(l))return;
     visit(19);
  }
};
void cases(Basis H,int f){
 auto a=low::equations(H);
 low::Row lo={-32,-32,-32,-32,-32},hi={64,64,32,32,32};
 vector<Vec<10>> rows;
 low::enumerate(a,lo,hi,nullptr,[&](const low::Row& r){
    if(!low::vacuum(r,12)||(r[1]==64&&(f==2||r[0]==64)))return;
    low::Row l,t;
    for(int i=0;i<2;i++){
       l[i]=2*max(r[i],-2*r[i])-64;t[i]=64;
    }
    for(int i=2;i<5;i++)l[i]=-(t[i]=64-2*abs(r[i]));
    low::enumerate(a,l,t,&r,[&](const low::Row& v){
       if(min({abs(v[2]),abs(v[3]),abs(v[4])})==64)return;
       totals[0]++;
       Vec<10> q{};
       for(int i=0;i<5;i++){q[i]=r[i];q[i+5]=v[i];}
       rows.push_back(q);
    });
 });
 if(rows.empty())return;
 Check w(H,f);
 for(auto q:rows){
    for(int i=0;i<10;i++)w.z[20+i]=q[i]*128;
    w.test();
 }
}
// r15=1 implies the mode at twenty cannot vanish on p.
void unramified(){
 int n=0;
 for(auto [code,q]: ::U)if(!(code/256%2)){
    while(residue(q)!=one)q=q*generator;
    for(int r=0;r<(code<600?15:1);r+=5)
    for(F a:lifts[1])for(F b:lifts[2]){
       F z=q*a*b*powr(generator,r),u=z;
       for(int i=1;i<8;i+=2)u[i]=0;
       F v=z-u;
       F h=u+expand(u,G[2]),k=v-expand(v,G[4]);
       bool valid=false;
       for(int i=0;i<8;i++)if((h[i]|k[i])&7)valid=true;
       assert(valid);n++;
    }
 }
 assert(n==2560);
}
void inputs(){
 int l;cin>>l;
 for(int f=1;f<=2;f++){
    cuts[f].resize(l);
    for(auto&v:cuts[f])v.read();
 }
 cin>>l;
 for(int i=0;i<l;i++){
    Energy a;for(int&v:a)cin>>v;
    killed.insert(a);
 }
 assert(cin&&int(killed.size())==l);
}
}
#ifndef OCT60_FURTHER
int main(){
 using namespace gg;
 low::init();unramified();inputs();
 setupstable();field();
 int n=0;
 for(auto& [H,codes]:orders)if(index2(H)==12){
    cases(H,*codes.begin()<600?1:2);++n;
 }
 assert(n==490);
 for(auto x:totals)cout<<x<<" ";
 cout<<"\n";
}
#endif
