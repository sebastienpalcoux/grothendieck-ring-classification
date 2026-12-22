// Contact at three on conductor eight, valuation seven. C++17 with assertions.
// Arguments: projection catalog, input with at most three active modes,
// verified angular rows, output of remaining lifts.
#include "verification.hpp"
#include <unordered_map>
#define OCTMULTILOSSPAIR_INCLUDE
#include "octmultilosspair.cc"
#define OCTMULTISCALAR_INCLUDE
#include "octmultiscalar.cc"

namespace sevencontact120 {
using namespace partial120;
using losspair120::Low;
using four120::PS;
using Path=vector<int>;
F mass(const LowRecord&r){auto&p=r.p; F b{};int i=0;for(int j:{12,13,3,5,4,6})b[i++]=p[j]/2048;return b;}
F signs(const F&b,const Signed&a){
   F s{};for(int i=0;i<6;i++){
      if(b[i]&&abs(int(a.xy[i+6]))==b[i])s[i]+=4*signum(a.xy[i+6]);
      if(abs(int(a.xy[i]))==32-b[i])s[i]+=signum(a.xy[i]);
   }
   return s;
}
void impose(Low&u,F b,const Signed&a){
  for(int i=0;i<6;i++){
      System::Row w{};
      if(b[i]&&abs(int(a.xy[i+6]))==b[i]){w={};w[14+i]=1;w[i+7]=U(2*signum(a.xy[i+6]));u.T.add(w);}
      if(abs(int(a.xy[i]))==32-b[i]){w={};w[14+i]=1;w[i]=U(-4*signum(a.xy[i]));u.T.add(w);}
  }
}
int exact(const Low&u,int m){
  for(int j=8;j>0;j--){
     System::Row w{};for(int i=2;i<6;i++)if(m>>i&1)w[14+i]=u.m>>j;
     auto A=u.T;if(!A.add(w))return j;
  }
  return 0;
}
int hm(F b){
  int t=0;
  for(int g=1;g<8;g++){
     int m=0;for(int i=2;i<6;i++)if(b[i])m|=sign(g,label[i])<0?1:2;
     if(m!=3)t|=1<<g;
  }
  return t;
}
int bmin(F b){
  int d=0;
  for(int g=0;g<8;g++){
      int v=64;for(int i=2;i<6;i++)v+=sign(g,label[i])*b[i]/8;
      d=max(d,4-ord2(v));
  }
  return d;
}
struct Restrict {
  map<tuple<Basis,int,int>,Lattice> R;
  map<tuple<Basis,int,int,F,F>,int> C;
  map<Basis,int> idx;
  vector<Basis> E;
  vector<int> state;
  Lattice lattice(Basis B,int h,int d){
     auto N=split120::recover(B);
     for(int g=1;g<8;g++)if(h>>g&1)for(int i=0;i<8;i++){
         F t{};
         for(int j=0;j<8;j++)t[j]=(32>>d)*(basis[j]-act(g,basis[j]))[i];
         N.add(t);
     }
     auto Y=orth(N);assert(RP::closed(Y));return Y;
  }
  int get(const LowRecord&r,const Signed&a,int h,int d){
     auto z=split120::column(r,a,0),y=split120::column(r,a,1);
     auto[it,fresh]=C.try_emplace(make_tuple(r.E,h,d,z,y),-1);
     if(!fresh)return it->second;
     auto key=make_tuple(r.E,h,d);
     auto q=R.find(key);
     if(q==R.end())q=R.emplace(key,lattice(r.E,h,d)).first;
     auto L=scale(q->second,z,32);
     if(!L.contains(y))return -1;
     for(int g=0;g<8;g++)if(!L.contains(act(g,z)))return -1;
     auto N=dual(L);auto[j,b]=idx.try_emplace(N,E.size());
     if(b){E.push_back(N);state.push_back(0);}
     return it->second=j->second;
  }
};

// Project the row equations onto x and T, keeping the active entries last.
struct Datum{
 F t{},x{};int s=0,mask=0,n=0;
 auto as()const{return tie(s,mask,n,t,x);}
 bool operator<(const Datum&a)const{return as()<a.as();}
};

struct Traits{
 F b{},X{},Y{},xn{},tn{},xt{};
 Mat C{};
 int h,w;
 Traits(const LowRecord&r,const Signed&a,int w):b(mass(r)),X(mirror120::column(r,a)),h(hm(b)),w(w){
    for(int j=0;j<6;j++){
       Y[j]=a.xy[j+6];
       assert(0<=b[j]&&b[j]<32);
       xn[j]=8*(32*(32-b[j])-X[j]*X[j]);
       if(j>=2){
         assert(b[j]%8==0);
         tn[j]=b[j]*(32-b[j])/8;
         xt[j]=b[j]*X[j];
       }
    }
    int d=r.p[7]/2048,v=r.p[9]/2048;
    xn[6]=2*32*(32-d+v+2*X[6])-8*X[6]*X[6];
    C=local_row(X);
    for(auto y:C)assert((y-Z{1}).div(2));
 }
 void tighten(Low&u)const{
    for(int g=0;g<8;g++)for(int h1=1;h1<8;h1++)if(h>>h1&1){
       int z=g^h1;if(z<=g)continue;
       array<System::Row,4> eq{};
       for(int i=0;i<7;i++){
          Z v{},y{};
          for(int k=0;k<4;k++){
            v=v+four120::root[k]*U(D0[(g&4)+k][i]);
            y=y+four120::root[k]*U(D0[(z&4)+k][i]);
          }
          auto p=v.shift(g)*C[z]-y.shift(z)*C[g];
          int j=0;for(U t:{p.a,p.b,p.c,p.d})eq[j++][i]=t*(System::m>>(w+3));
       }
       for(auto&r:eq)u.T.add(r);
    }
    for(int g=0;g<8;g++){
       System::Row row{};
       for(int i=2;i<6;i++)row[14+i]=U(sign(g,label[i]))*(System::m>>(9-w));
       u.T.add(row);
    }
 }
};
struct XList{
  static constexpr int m=System::m;
  const Traits&P;
  int q;
  vector<Datum> rows;
  Tri<21> T{m};
  Datum a;
  int s;
  F lim{};
  XList(const Traits&P,int q=2):P(P),q(q){}

  void generate(const Low&u){
      int l=label[q];
      for(int k=0;k<8;k++){
         int m=0;
         for(int i=1;i<8;i++)if(sign(i^l,k)>0)m|=1<<i;
         begin(u,m,k?4:8);
      }
      begin(u,1<<l,2);
      for(int k=1;k<8;k++)begin(u,(1<<l)|(1<<k),k==l?1:2);
  }
  void begin(Low u,int h,int d){
      s=d;a.mask=h;a.s=d;
      for(int i=0;i<7;i++){
         if(!(h>>label[i]&1))for(int j=0;j<3;j++)u.vanish(i+7*j);
         assert(P.xn[i]>=0);
         lim[i]=isqrt(P.xn[i]/s);
      }
      int v[]={13,7,8,9,10,11,12,14,15,20,6,5,4,3,2,1,0,19,18,17,16};
      Tri<21> R(m);
      for(auto&r:u.T.A){
          System::Row z{};for(int i=0;i<21;i++)z[i]=r[v[i]];R.add(z);
      }
      R.reduce();T=R;rec(20);
  }
  F coords{};
  int nmax;
  bool orbit(bool only){
    for(int g=1;g<8;g++){
       int z=0;
       for(int i=2;i<6;i++)if(a.t[i]&&sign(label[i]^label[q],g)<0){
          z=a.t[i];break;
       }
       if(z<0)return false;
       if(z||only)continue;
       for(int i=0;i<7;i++)if(a.x[i]&&sign(label[i]^label[q],g)<0){
          if(a.x[i]>0)return false;break;
       }
    }
    return true;
  }
  array<U,21> vals{};
  void rec(int j){
     if(j==16){
        if(!a.t[q]||!orbit(true))return;
        nmax=28;
        for(int g=0;g<8;g++){
           int v=0;for(int i=2;i<6;i++)v+=a.t[i]*sign(g,label[i]);
           if(v)nmax=min(nmax,4*(3+ord2(abs(v))));
        }

     }
     if(j==9){

        if(!orbit(false))return;
        auto c=local_row(a.x);
        int n=PS::sval(c[0]);
        if(n>=nmax||PS::sval(c[4])!=n)return;

        auto z=four120::Pair::shrink(c[0],n);
        for(auto v:c)if(!(four120::Pair::shrink(v,n)-z).div(2))return;

        a.n=n;rows.push_back(a);return;
     }
     auto&r=T.A[j];U x=0;
     for(int i=j+1;i<21;i++)x-=r[i]*vals[i];
     x&=m-1;if(x%r[j])return;
     int step=m/r[j],t=x/r[j];
     if(j>=17){
       int i=22-j,L=isqrt(P.tn[i]/s);
       for(int v=(q==i?1:-L);v<=L;v++)if((32*v-t)%step==0){
           a.t[i]=v;vals[j]=U(32*v);rec(j-1);
       }
       return;
     }
     int i=16-j,L=lim[i];
     for(int v=-L+rem2(t+L,step);v<=L;v+=step){
         int y=a.t[i];
         if(i>=2&&i<=5){
             int t=P.xt[i]-s*v*y;
             if((P.tn[i]-s*y*y)*(P.xn[i]-s*v*v)<t*t)continue;
         }
         a.x[i]=v;vals[j]=U(v);rec(j-1);
     }
  }
};
struct SQ{
 F tn,xn,xt;
 explicit SQ(const Traits&t):tn(t.tn),xn(t.xn),xt(t.xt){}
 bool cut(const Datum&d){
    for(int i=0;i<7;i++){
       int x=d.x[i],u=d.t[i],s=d.s;
       tn[i]-=s*u*u;xn[i]-=s*x*x;xt[i]-=s*u*x;
       if(tn[i]<0||xn[i]<0||tn[i]*xn[i]<xt[i]*xt[i])return false;
    }
    return true;
 }
};

// Fixed linear combinations of the local moment tests for four translations.
using u64=uint64_t;
struct Key{
   // Four projection values modulo 256 stored in nonadjacent words.
   u64 z=0;
   static constexpr u64 mask=0x00ff00ff00ff00ffULL;
   Key operator+(Key w)const{return {(z+w.z)&mask};}
   Key operator-(Key w)const{return {(z+0x0100010001000100ULL-w.z)&mask};}
   Key operator*(U n)const{return {(z*(n&255))&mask};}
};
struct Test{
   int q;
   int a=0;
   int L=0;
   int red=0;
   F b{},wa{};
   Mat C{};
   Test(const Traits&P,int q):q(q),b(P.b),C(P.C){
       for(int g=0;g<8;g++){
          bool ok=true;
          for(int i=2;i<6;i++)if(b[i]&&i!=q&&sign(g,label[i]^label[q])>0)ok=false;
          if(ok){wa[0]=1;wa[g]=sign(g,label[q]);L=2;break;}
       }
       if(!L){for(int g:{0,1,4,5})wa[g]=sign(g,label[q]);L=4;}
       red=4/L;
   }
   static constexpr int K=35*4*4;
   Key calc(const Mat&C,int n,const array<F,4>&W,int r)const{
      static const auto table=[](){
         array<u64,K>H{};U a=204859;
         for(auto&i:H){
            for(int k=0;k<4;k++){a=a*1664525+1013904223;i=i*65536+(a>>24);}
         }
         return H;
      }();
      Z v[8],d[8][8];
      for(int i=0;i<8;i++)v[i]=four120::Pair::shrink(C[i],n);
      for(int i=0;i<8;i++){
          auto u=v[i].inv();d[0][i]=Z{1};
          for(int h=1;h<8;h++)d[h][i]=v[i^h]*u-Z{U(sign(4,h))};
      }
      int k=0;Key ret;
      for(int g=1;g<8;g++)for(int h=0;h<=g;h++){
         Z x[4]{};
         for(int l=0;l<8;l++){
            auto t=d[g][l]*d[h][l];
            for(int j=0;j<4;j++)x[j]=x[j]+t*U(W[j][l]);
         }
         for(auto y:x){
            assert(y.div(r));const U mul=(g==h?1:2)*(L==2?1:2);
            for(U w:{y.a,y.b,y.c,y.d}){
               U p=((w/r)*mul)&255;
               if(p)ret=ret+Key{table[k]}*p;
               ++k;
            }
         }
      }

      // Integral coordinates of the seven shifted ratios.
      static constexpr int ML=12;
      static const auto lin=[](){
         array<array<U,28>,ML> L{};U q=34319;
         for(auto&v:L)for(auto&x:v){q=q*1664525+1013904223;x=q>>24;}
         return L;
      }();
      U A[ML][8]{};
      for(int k=0;k<8;k++)for(int h=1;h<8;h++){
          auto y=d[h][k];int j=4*(h-1);
          for(int i=0;i<ML;i++)A[i][k]+=lin[i][j]*y.a+lin[i][j+1]*y.b+lin[i][j+2]*y.c+lin[i][j+3]*y.d;
      }
      static const auto sec=[](){
         array<u64,4*(ML*(ML+1)/2+ML)>H{};U a=23415;
         for(auto&i:H)for(int k=0;k<4;k++){a=a*1664525+1013904223;i=i*65536+(a>>24);}
         return H;
      }();
      int z=0;
      for(int i=0;i<ML;i++)for(int j=-1;j<=i;j++){
         U x[4]{};
         for(int l=0;l<8;l++){
           U t=A[i][l]*(j<0?A[i][l]*A[i][l]:A[j][l]);
           for(int p=0;p<4;p++)x[p]+=t*U(W[p][l]);
         }
         for(U y:x){
            assert(y%r==0);U t=y/r*L&255;
            if(t)ret=ret+Key{sec[z]}*t;
            ++z;
         }
      }
      assert(k==K);return ret;
   }
   Key item(const Datum&z)const{
      array<F,4>W{};
      int j=0;
      for(int r:{0,1,4,5}){
         for(int g=0;g<8;g++)for(int i=2;i<6;i++){
            W[j][g]+=sign(label[q],g)*z.t[q]*sign(label[i],r^g)*z.t[i];
         }
         ++j;
      }
      return calc(local_row(z.x),z.n,W,8/z.s);
   }
   Key goal()const{
      array<F,4>W{};int j=0;
      for(int r:{0,1,4,5}){
         for(int g=0;g<8;g++){
           int u=(16/L)*wa[g]-b[q]/8*sign(label[q],g);
           int v=16*(g==r);
           for(int i=2;i<6;i++)v-=b[i]/8*sign(label[i],g^r);
           W[j][g]=-u*v;
         }
         ++j;
      }
      return calc(C,0,W,1);
   }
};
bool frob(const Datum&d,const Traits&t,int n=6){
 auto a=local_row(d.x);Mat c{};
 for(int g=0;g<8;g++)c[g]=four120::Pair::shrink(a[g],d.n);
 auto u=t.C[0].inv();
 for(int k=0;k<8;k++)for(int i=0;i<8;i++)if(PS::sval(c[k^i]-c[k]*t.C[i]*u)<n)return false;
 return true;
}

// Two masks of possible signatures per group, unrestricted and at contact.
int tagk(F z,int n){
    auto p=second120::profile(z,n,false);assert(p);
    int h=six120::C.masks[p->first].sig;if(h&1)h^=255;
    for(int i=1;i<=7;i++){
       int m=0;for(int g=0;g<8;g++)if(sign(g,i)<0)m|=1<<g;
       if(h==m)return i;
    }
    return 0;
}
F r2(){return basis[3]-3*::x;}
F parity6(const F&z){return residue(prod(r2(),residue(z,4)),4);}
F pc6(Z c,int n){
   auto y=threefinish120::convert(c.divide(n/4));
   if(n%4){assert(n%4==2);y=half(prod(r2(),y));}
   assert(six120::res(y)==1);
   return y;
}
F rem6(F z){auto y=parity6(z);return min(y,residue((-1)*y,4));}
struct Signature{
   Basis W;
   set<int> z3;
   int code(F z,int n,bool ind){
      auto v=second120::profile(z,n,ind);assert(v);
      auto[m,r]=*v;int c=99999;
      for(int g=0;g<8;g++){
         int k=0;for(auto u:normalodd(act(g,r),3))k=3*k+u;c=min(c,k);
      }
      return c*2+(m&1);
   }
   map<pair<int,int>,map<F,array<int,2>>> data;
   vector<F> beta;
   Signature(const Basis&E):W(doubled(E)){
      set<F>C;
      induction(W).each([&](F z){
        if(!six120::C.good(residue(z,16),0,true))return false;
        bool ok=true;
        for(int g=1;g<8;g++)if(parity6(act(g,z)-sign(g,4)*z)!=F{})ok=false;
        assert(ok);
        z3.insert(code(z,0,true));C.insert(residue(z,4));return false;
      });for(auto x:C)beta.push_back(x);
   }
   const map<F,array<int,2>>& get(int n,int mask){
      auto[it,fresh]=data.try_emplace({n,mask});
      auto&M=it->second;if(!fresh)return M;
      auto R=kernel(W,mask);for(int i=0;i<n;i++)cut(R);
      assert(!(n%2)&&n<=20);
      F v=power(rho,n,1024);
      for(int&r:v)r>>=n/4;
      if(n%4)v=half(prod(r2(),v));
      auto emit=[&](F z){
         z=residue(z,16);auto y=times2(v,z,4);
         for(int h=0;h<8;h++){
            auto k=sign(h,4)*((n%4)?sign(h,2):1);
            if(parity6(act(h,y)-k*y)!=F{})return false;
         }
         bool rough=(mask==254&&n>12);
         if(!rough&&!six120::C.good(z,n,false))return false;
         auto b=rem6(y);
         int k=rough?255:1<<tagk(z,n);
         M[b][0]|=k;if(rough||z3.count(code(z,n,false)))M[b][1]|=k;return false;
      };
      if(R.size()==1){
         if(res(R[0])==1)emit(R[0]);return M;
      }
      Slice S(R,n);
      if(mask==254&&n>12){
          if(S.empty)return M;
          auto rec=[&](auto&&self,int j,F z)->void{
             if(j==int(S.R.size())){emit(z);return;}
             int l=max(0,(9-S.v[j])/4);
             for(int i=0;i<(1<<l);i++){self(self,j+1,z);z=residue(z+S.R[j],16);}
          };
          rec(rec,0,residue(S.x,16));
      }else S.each(emit);
      return M;
   }
   array<int,2> test(const Datum&d,const Traits&t){
      auto&M=get(d.n,d.mask);if(M.empty())return {};
      auto c=pc6(local_row(d.x)[0],d.n);
      auto u=times2(c,threefinish120::convert(t.C[0].inv()),4);
      array<int,2> h{};
      for(auto b:beta){
        auto p=rem6(times2(u,b,4));
        if(M.count(p))for(int i=0;i<2;i++)h[i]|=M.at(p)[i];
      }
      return h;
   }
};

// Eight field elements carried modulo 128. The entries are the normalized
// dimension, its square, twice each shifted ratio and each shifted square.
using Jet=array<F,8>;
using JetRow=RowU<64>;
Jet jet(F y){
    Jet u{};u[0]=y;u[1]=times2(y,y,128);
    F v=power(y,767,128);
    assert(times2(v,y,128)==::one);
    for(int i=0;i<3;i++){
        auto h=times2(act(1<<i,y),v,128);
        u[2+i]=residue(2*(h-::one),128);u[5+i]=residue(times2(h,h,128)-::one,128);
    }
    return u;
}
struct Bundle{
    Jet x{};
    Tri<64> span{128};
    vector<Jet> R;
    bool hit=false;
    set<F> known;
    void insert(const Jet&v){
       JetRow d{};for(int i=0;i<64;i++)d[i]=v[i/8][i%8];
       span.add(d);
    }
    void add(F z,const vector<F>&H){
       Jet v=jet(z);
       if(!hit){hit=true;x=v;}else{
          Jet d;for(int i=0;i<8;i++)d[i]=v[i]-x[i];insert(d);
       }
       Jet u{};u[0]=2*v[0];u[1]=8*v[1];insert(u);
       u[0]={};u[1]=8*v[1];insert(u);
       if(known.insert(residue(z,16)).second){
          for(auto&t:H){
             auto d=jet(residue(z+t,128));
             for(int i=0;i<8;i++)d[i]=d[i]-v[i];
             insert(d);
             Jet y{};y[0]=2*d[0];insert(y);
          }
       }
    }
    void finish(){
        if(!hit)return;span.reduce();
        for(int i=0;i<64;i++)if(span.A[i][i]!=128){
           Jet y{};for(int j=0;j<64;j++)y[j/8][j%8]=span.A[i][j];
           R.push_back(y);
        }
    }
};
struct Uniform{
   Basis W;
   map<pair<int,int>,map<F,Bundle>> cache;
   Uniform(const Basis&E):W(doubled(E)){}
   const map<F,Bundle>&get(int n,int mask){
      auto[it,fresh]=cache.try_emplace({n,mask});auto&M=it->second;
      if(!fresh)return M;
      auto R=kernel(W,mask);for(int i=0;i<n;i++)cut(R);
      bool ind=mask==255;
      F v=power(half(power(rho,4,256)),n/4,128);

      assert(n%4==0);
      v=residue(v,128);
      int cut0=mask==254&&n>4?12:16;
      vector<F> H;
      auto emit=[&](F z){
         z=residue(z,128);auto y=times2(v,z,128);
         for(int h=0;h<8;h++){
            int k=sign(h,4);
            if(parity6(act(h,y)-k*y)!=F{})return false;
         }
         if(cut0==16&&!six120::C.good(residue(z,16),n,ind))return false;
         M[rem6(y)].add(y,H);return false;
      };
      if(R.size()==1){
         if(res(R[0])==1)emit(R[0]);
      }else{
        auto S=ind?induction(W):Slice(R,n);
        if(S.empty)return M;
        for(int i=0;i<int(S.R.size());i++){
           int l=max(0,(cut0+3-S.v[i])/4);
           F y=times2(v,residue((1<<l)*residue(S.R[i],128),128),128);
           if(y!=F{})H.push_back(y);
        }
        auto rec=[&](auto&&self,int j,F z)->void{
           if(j==int(S.R.size())){emit(z);return;}
           int l=max(0,(cut0+3-S.v[j])/4);
           for(int i=0;i<(1<<l);i++){self(self,j+1,z);z=residue(z+S.R[j],128);}
        };
        rec(rec,0,residue(S.x,128));
      }
      for(auto&[_,b]:M)b.finish();
      return M;
   }
};
template<int K>struct Linear{
  using Row=RowU<K>;
  struct Corner{
     Row target{};
     vector<Row> free;

  };
  Uniform&A;const Traits&t;const XList&B;
  int q;
  Test T;
  struct Local{
      int n,s,m,b;
      Mat c{};
      F M[8]{},U[8]{};
      F W[4]{};
      int score=0;
      Local(const Linear&X,const Datum*d){
         auto&t=X.t;int q=X.q;auto&A=X.T;assert(A.L==2);
         n=d?d->n:0;s=d?d->s:8;m=d?d->mask:255;b=d?d->t[q]:-t.b[q]/8;
         c=d?local_row(d->x):t.C;
         score=d?d->s*b:8*b;
         int covered=0;
         for(int g=0;g<8;g++){
           M[g]=pc6(c[g],n);
           U[g]=power(M[g],383,64);assert(times2(U[g],M[g],64)==::one);
           if(d){
              if(covered>>g&1)continue;
              for(int h=0;h<8;h++){
                bool dup=true;
                for(int k=1;k<8;k++)if((m>>k&1)&&sign(h,k^label[q])<0)dup=false;
                if(dup)covered|=1<<(h^g);
              }
           }
           int i=0;
           for(int r:{0,1,4,5}){
              int z=0;
              if(d){
                 for(int j=2;j<=5;j++)z+=sign(label[j],g^r)*d->t[j];
                 z*=b*sign(label[q],g);
              }else{
                 z=16*(g==r);
                 for(int j=2;j<=5;j++)z-=t.b[j]/8*sign(label[j],g^r);
                 z*=8*A.wa[g]-t.b[q]/8*sign(label[q],g);
              }
              if(t.w==4)W[i++][g]=z;else{assert(!(z%2));W[i++][g]=z/2;}
           }
         }
      }
      Row eval(const Jet&jt,int q,bool point){
         int i=find(eta.begin(),eta.end(),label[q])-eta.begin();
         Row v{};v[0]=(score*(1<<(n/4)))*radical(jt[0])[i];
         uint32_t state=5737282;
         for(int p=0;p<8;p++){
            F Y[8];
            for(int g=0;g<8;g++){
               F y=act(g,jt[p]);
               if(p==0)y=times2(U[g],y,128);
               if(p==1)y=times2(U[g],times2(U[g],y,128),128);
               if((p==0||p==1)&&point){
                   if(m==255)assert(residue(y,2)==::one);
                   y=y-::one;
               }
               if(p==0)y=2*y;
               Y[g]=y;
            }
            for(auto&r:W){
               F d{};for(int g=0;g<8;g++)d=d+r[g]*Y[g];
               for(auto a:d){
                  state=state*1664525u+1013904223u;v[1+((state>>16)%(K-1))]+=a;
                  state=state*1664525u+1013904223u;v[1+((state>>16)%(K-1))]-=a;
               }
            }
         }
         return v;
      }
      Corner calc(const Bundle&b,int q){
         Corner c{};c.target=eval(b.x,q,true);for(auto&z:b.R)c.free.push_back(eval(z,q,false));return c;
      }
  };
  using Options=map<F,Corner>;
  vector<Options>C;
  Options root;
  vector<bool> done;
  Linear(Uniform&A,const Traits&t,const XList&B):A(A),t(t),B(B),q(B.q),T(t,q),C(B.rows.size()),done(B.rows.size()){
     load(nullptr,root);
  }
  void load(const Datum*d,Options&W){
      Local M(*this,d);
      for(auto&[_,b]:A.get(M.n,M.m)){
         F k=rem6(times2(M.U[0],b.x[0],64));
         assert(W.emplace(k,M.calc(b,q)).second);
      }
  }
  bool ok(const Path&v){
    for(int i:v){
       if(!done[i]){load(&B.rows[i],C[i]);done[i]=true;}
       if(C[i].empty())return false;
    }
    for(auto&[k,w]:root){
       bool ok=true;auto z=w.target;Tri<K> T(128);
       for(auto&x:w.free)T.add(x);
       for(int i:v){
          auto it=C[i].find(k);if(it==C[i].end()){ok=false;break;}
          auto&a=it->second;for(int j=0;j<K;j++)z[j]+=a.target[j];for(auto&x:a.free)T.add(x);
       }
       if(ok&&!T.add(z))return true;
    }
    return false;
  }
};

// Choose a contact group u. Split the remaining ordered multiset at
// the first group bringing the weight to at least half its required sum.
struct Select {
 const Traits&t;
 const XList&B;
 const vector<array<int,2>>& m;
 vector<int> weight;
 vector<Key> keys;
 vector<bool> done;
 Key goal;
 Test T;
 const vector<Datum>&R;
 bool complete=true;
 int q;
 ll visits=0,checks=0,choices=0,full=0,match=0,pass=0;
 Select(const Traits&t,const XList&B,const vector<array<int,2>>& m):t(t),B(B),m(m),T(t,B.q),R(B.rows),q(B.q){
    for(auto&d:R)weight.push_back(d.s*d.t[q]*d.t[q]);
    keys.resize(m.size());done.resize(m.size());goal=T.goal();assert(T.L==2);
 }
 Key code(int i){
    if(!done[i])keys[i]=T.item(R[i]),done[i]=true;
    return keys[i];
 }
 struct Part{
    Key cost;
    array<int,8> v{};
    int len=0;
    int first()const{return len?v[0]:9999999;}
    int last()const{return len?v[len-1]:0;}
 };
 vector<Part> bucket[17];
 unordered_multimap<u64,int> index[17];
 vector<int> items;
 int n;
 ll cap=400000000;
 void rec(int l,int k,SQ x,Part p){
    if(!complete)return;
    int a=bucket[k].size();bucket[k].push_back(p);index[k].emplace(p.cost.z,a);
    if(k+2>n/2)return;
    visits+=int(items.size())-l;
    if(visits>cap){complete=false;return;}
    for(int i=l;i<int(items.size());i++){
       int j=items[i];
       if(k+weight[j]>n/2)continue;
       auto y=x;
       if(!y.cut(R[j]))continue;
       auto z=p;assert(z.len<8);
       z.v[z.len++]=j;z.cost=z.cost+code(j);
       rec(i,k+weight[j],y,z);
    }
 }
 template<class Fun>
 bool search(Fun fn){
    for(int u=0;u<int(m.size());u++)if(m[u][1]){
       ++choices;
       n=t.tn[q]-weight[u];assert(n>=0&&n<=32);
       for(int l=0;l<=n/2;l++){bucket[l].clear();index[l].clear();}
       SQ x(t);if(!x.cut(R[u]))continue;
       auto key=goal-code(u);
       if(!n){if(m[u][1]==(1<<label[q]))continue;if(!key.z&&fn(Path{u}))return true;continue;}
       items.clear();
       bool enforce=m[u][1]==(1<<label[q]);
       int need=enforce?R[u].s*R[u].t[q]:0;
       for(int i=0;i<int(m.size());i++){
           if(weight[i]>n)continue;
           if(need>n)continue;
           if(need==n&&(!(m[i][0]&(1+(1<<label[q])))||R[i].t[q]!=1))continue;
           SQ y=x;if(!y.cut(R[i]))continue;items.push_back(i);
       }
       rec(0,0,x,{});
       if(!complete)return false;
       for(int i:items){
           Key target=key-code(i);
           for(int l=max(0,n/2-weight[i]);l<n/2&&l<=n-weight[i];l++){
              int r=n-l-weight[i];
              if(bucket[l].empty()||bucket[r].empty())continue;
              auto a=l,b=r;
              bool flip=bucket[a].size()>bucket[b].size();
              if(flip)swap(a,b);
              visits+=bucket[a].size();
              if(visits>cap){complete=false;return false;}
              for(auto&v:bucket[a]){
                  if(flip?i>v.first():i<v.last())continue;
                  auto [p,end]=index[b].equal_range((target-v.cost).z);
                  for(;p!=end;p++){
                      if(++checks>cap){complete=false;return false;}
                      auto&w=bucket[b][p->second];
                      if(flip?i<w.last():i>w.first())continue;
                      auto y=x;bool ok=y.cut(R[i]);int count=m[i][0]&(1+(1<<label[q]))?R[i].s*R[i].t[q]:0;
                      for(auto z:{&v,&w})for(int j=0;j<z->len&&ok;j++){
                         int k=z->v[j];ok=y.cut(R[k]);
                         if(m[k][0]&(1+(1<<label[q])))count+=R[k].s*R[k].t[q];
                      }
                      if(!ok)continue;
                      full++;
                      if(count<need)continue;
                      match++;
                      Path a{u,i};for(auto z:{&v,&w})a.insert(a.end(),z->v.begin(),z->v.begin()+z->len);
                      if(fn(a))return true;
                  }
              }
           }
       }
    }
    return false;
 }
};

struct Check {
    Restrict R;
    map<pair<int,Basis>,Low> systems;
    map<int,Signature> signs3;
    map<int,Uniform> spaces;
    set<tuple<int,int,int,F,F>> done;
    ll need[4]{},runs[5]{},rows=0,eligible=0,contact=0,reaches=0,linear=0;
    bool test(int e, const Basis&E,Traits&t,Low u){
        ++runs[t.w];
        t.tighten(u);
        for(int i=2;i<6;i++)assert(exact(u,1<<i)>=5);
        for(int i=0;i<8;i++)assert(PS::sval(t.C[i]-t.C[0]*U(sign(4,i)))>=6);
        XList B(t,2);B.generate(u);
        auto&Y=B.rows;rows+=Y.size();
        auto&C=signs3.try_emplace(e,E).first->second;
        vector<array<int,2>> m;
        int k=0;
        for(auto&d:Y){
            if(!frob(d,t))continue;
            auto h=C.test(d,t);
            if(!h[0])continue;
            assert(d.n%4==0&&d.s*d.t[2]*d.t[2]>=2);
            assert(__builtin_popcount(unsigned(d.mask))>=2);
            m.push_back(h);contact+=bool(h[1]);Y[k++]=d;
        }
        Y.resize(k);eligible+=k;
        Select T(t,B,m);
        auto&space=spaces.try_emplace(e,E).first->second;
        optional<Linear<32>> X;
        bool ok=T.search([&](const Path&a){
            ++linear;
            if(!X)X.emplace(space,t,B);
            return X->ok(a);
        });
        reaches+=T.full;
        assert(T.complete);
        return ok;
    }
    void exclude(const vector<Basis>&O,const LowRecord&r,const Signed&a){
        auto b=mass(r);
        assert(bmin(b)==3&&b[2]&&b[2]%8==0);
        assert(!(b[2]&&b[3]&&b[4]&&b[5]));
        ++need[b[2]/8];
        for(int w:{3,4}){
            Traits t(r,a,w);
            int e=R.get(r,a,t.h,w);
            if(e<0)continue;
            Basis E=R.E[e];
            auto[it,fresh]=systems.try_emplace(make_pair(r.id,E));
            if(fresh)it->second.parity(O.at(r.id),E);
            auto u=it->second;u.known(r.p);impose(u,b,a);
            int d=exact(u,60);
            if(w==3&&d<5)assert(R.get(r,a,t.h,4)<0);
            bool last=d>=6;
            if(done.emplace(a.pos,e,w,t.X,signs(b,a)).second){
                assert(!test(e,E,t,u));
            }
            if(last)break;
        }
    }
    void run(const char*prefix,const char*source,const char*certificate,const char*dest){
        low120::init();
        second120::normalizer=prod(global120::generators[4],global120::generators[4]);
        auto L=catalog(prefix);auto O=basefour::orders(5,0);
        set<array<int,17>> required;
        ifstream inp(certificate);assert(inp);string line;
        while(getline(inp,line)){
           array<int,17> z{};istringstream f(line);
           for(int&x:z){assert(f>>x);x*=2048;}
           assert(!z[0]&&!z[1]&&!z[2]);required.insert(z);
        }
        assert(required.size()==123);
        ifstream f(source,ios::binary);ofstream o(dest,ios::binary);assert(f&&o);
        Signed a;ll n=0,kept=0;
        while(a.read(f)){
           ++n;
           auto&r=L.at(a.pos-1);
           if(!required.count(r.p)){a.write(o);++kept;continue;}
           exclude(O,r,a);
        }
        o.close();assert(o&&f.eof()&&n==58320&&kept==18750);
        cout<<"Required "<<need[1]<<" "<<need[2]<<" "<<need[3]<<endl;
        cout<<"Systems "<<R.E.size()<<" "<<runs[3]<<" "<<runs[4]<<endl;
        cout<<"Groups "<<rows<<" "<<eligible<<" "<<contact<<endl;
        cout<<"Matches "<<reaches<<" "<<linear<<endl;
    }
};
}
#ifndef OCTMULTISEVENCONTACT_INCLUDE
int main(int argc,char**argv){
    assert(argc==5);
    sevencontact120::Check check;
    check.run(argv[1],argv[2],argv[3],argv[4]);
    return 0;
}
#endif
