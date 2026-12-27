// The masses (3/4,1/4) at eight and sixty. C++17 with assertions.
// Arguments: signed assignments from octmultiextra and file for the remainder.
#include "verification.hpp"
#include <sstream>
#include <cstring>
#define OCTMULTIEXTRA_INCLUDE
#include "octmultiextra.cc"
namespace quarter120 {
using namespace low120;
using namespace extra120;
using four120::root;
using four120::PS;
using Key=array<int,7>;
constexpr int q=32,M=1<<18,N=23;
using G23=Tri<N>;
using Eq=RowU<N>;
using Vec=array<int,N>;
// 0,1 : R4 imaginary coefficient index 1 (12,60)
// 2 : R4 index 0 at 60
// 3,4,5,6: R8 index 1 (40,24,120) and dummy
// 7...13 z, 14...20 x
// 21,22 : R8 active 8 and 60
int u(int j){return j==2?21:j;}
int delta(int j){return j==2||j==3?1:-1;}
G23 common(const Basis& W){
    static const auto maps=lens::highmaps();
    G23 G(M);
    for(int t=0;t<7;t++)for(auto a:D0){
        Eq r{};
        for(int j=0;j<7;j++){
            U x=a[j]*(M/8);
            if(t==0)r[14+j]+=x;
            if(t==1)r[7+j]+=x;
            if(t==2&&j<2)r[u(j)]+=x;
            if((t==3||t==4)&&2<=j&&j<6)r[u(j)]+=t==4?-delta(j)*x:x;
            if(t==5&&j==1)r[2]+=x;
            if(t==6&&j==1)r[22]+=x;
        }
        G.add(r);
    }
    for(auto z:W)for(int g=0;g<8;g++){
        F b=act(g,z),A[6][2]{};
        for(int t=0;t<=5;t++){
            for(int h=0;h<2;h++){
                F v{};
                for(int j=0;j<8;j++)v=v+b[j]*maps[h][j];
                A[t][h]=residue(v,8192);
            }
            b=act(5,times2(b,b,8192));
        }
        for(int t=0;t<=5;t++)for(int h=0;h<2;h++){
            U f=M/(8*q*(1<<t));
            for(int a=0;a<(1<<max(t-1,0));a++){
                Eq r{};
                for(int j=0;j<7;j++){
                    r[14+j]=(t?-f:f)*A[t][h][j];
                    if(t)r[7+j]=(t==1||(a&1)?f:-f)*A[t-1][h][j];
                    if(t>=2&&(a&1)&&j<2)
                        r[u(j)]=2*f*A[t-2][h][j]*(t==2||(a&2)?1:-1);
                    if(t>=3&&(a&1)&&2<=j&&j<6)
                        r[u(j)]=4*f*A[t-3][h][j]*(t==3||(a&4)?1:-1)*
                                ((a&2)?-delta(j):1);
                }
                if(t>=2&&!(a&1))r[2]=2*f*A[t-2][h][1]*(t==2||(a&2)?1:-1);
                if(t>=3&&(a%4==2))r[22]=4*f*A[t-3][h][1]*(t==3||(a&4)?1:-1);
                G.add(r);
            }
        }
    }
    G.reduce();
    return G;
}
struct Bound {
    Vec lim{},L{};
    int b2=0,b5=0;
    Bound(const Spec& a,G23& G){
        auto force=[&](int l,int h=-1,int b=0,int j=-1,int v=0){
            Eq r{};r[l]=1;if(h>=0)r[h]=b;if(j>=0)r[j]=v;G.add(r);
        };
        auto get=[&](int l){assert(a[off+l]%(D/q)==0);return a[off+l]/(D/q);};
        for(int j=0;j<6;j++){
            int m=get(A12+2*j),n=get(A12+2*j+1);
            int x=get(X12+j),y=get(Y12+j);
            lim[14+j]=8*(q*m-x*x);lim[7+j]=32*(q*n-y*y);
            if(j!=1){
                assert(m+n==q);
                lim[u(j)]=128*m*n;
                if(m&&m==abs(x))force(u(j),14+j,-4*signum(x));
                if(n&&n==abs(y))force(u(j),7+j,2*signum(y));
                if(j==2)b2=n;
            }else{
                b5=q-m-n;
                int y4=get(N12+1);
                lim[22]=128*b5*(q-b5);
                lim[1]=32*(q*(m+n)-(m-n)*(m-n));
                lim[2]=8*(4*q*b5-y4*y4);
                if(m&&m==abs(x))force(22,1,2,14+j,-8*signum(x));
                if(n&&n==abs(y))force(22,1,-2,7+j,-4*signum(y));
                if(!n)force(22,1,-2);
                if(2*b5==abs(y4))force(22,2,2*signum(y4));
            }
        }
        int r=get(X5);
        assert(2*get(T)-get(Y5)==q);
        lim[20]=4*q*(get(T)+r)-8*r*r;lim[13]=8*(q*q-get(Y5)*get(Y5));
        for(int j=0;j<N;j++)if(!lim[j])force(j);
    }
};
int measure(Mat c,int h){
    Z iv[8]{};
    for(int t=0;t<8;t++){assert(PS::sval(c[t])==2);c[t]=c[t].strip(2);iv[t]=c[t].inv();}
    int w=48;
    for(int u=1;u<8;u++){
      Mat f{};
      for(int g=0;g<8;g++)f[g]=c[g^u]*iv[g];
      for(int g=0;g<8;g++)if(sign(g,h)>0){
         w=min(w,PS::sval(f[g]-f[0]));
      }
    }
    return w;
}
struct Orbit{
    Key x;
    int a,b,n,size,mask;
    Mat c;
};
struct Rows{
    Stable& S;
    FSpace& R;
    G23 G;
    Bound B;
    int step,div=0;
    Key x{};
    vector<Orbit> rows;
    int calls=0,L=50000;
    int a,b;
    Rows(const Spec& spec, Stable& S,FSpace& R,const G23& g,const Basis&E):S(S),R(R),G(g),B(spec,G){
        static const Project p;
        for(int h=0;h<2;h++)for(const auto& w:E){
            Eq e{};
            for(int j=0;j<7;j++)e[14+j]=pairing(p.H[h][j],w)*(M/256);
            G.add(e);
        }
        for(auto& r:R.R){
            Eq v[4]{};
            for(int j=0;j<7;j++){
                Z h{};
                for(int g=0;g<8;g++){
                    Z w{};
                    for(int l=0;l<4;l++)w=w+root[l]*D0[(g&4)+l][j];
                    h=h+w.shift(g)*(root[0]-root[2])*S.q0[g]*R.at(r,g);
                }
                U f=M/(512*q);
                v[0][14+j]=h.a*f;v[1][14+j]=h.b*f;v[2][14+j]=h.c*f;v[3][14+j]=h.d*f;
            }
            for(auto w:v)G.add(w);
        }
        G.reduce();
        Mat c=S.C;for(auto&z:c)z=z.divide(11);
        int w=measure(c,7);assert(w>=8&&w<=28);
        div=w;
        step=512>>(w/4);
        for(a=0;a*a<=B.lim[21];a+=step/2)for(b=0;b*b<=B.lim[22];b+=step/2){
           if(!a&&!b)continue;
           if((a+b)%step)continue;
           if((a&&b)&&(2*a*a>B.lim[21]||2*b*b>B.lim[22]))continue;
           if((a*G.A[21][21]+b*G.A[21][22])%M||b*G.A[22][22]%M)continue;
           rec(6,(a?4:0)|(b?2:0));
        }
    }
    void rec(int j,int mask){
        if(++calls>L)return;
        if(j<0){
            Stable::Poly p{};copy(x.begin(),x.end(),p[0].begin());
            auto c=S.encode(p);
            int n=PS::sval(c[0]);
            if(n<2||n>=28||n!=PS::sval(c[4]))return;
            Mat f{};
            for(int g=0;g<8;g++)f[g]=c[g].strip(2)*S.q0[g];
            int m=PS::size(mask);
            for(int j=1;j<=2;j++){
               int v=j==1?b:a;
               int X=S.a[off+X12+j]/(D/32);
               int k=j==1?B.b5:B.b2;
               ll u=B.lim[14+j]-m*x[j]*x[j];
               ll z=B.lim[j==1?22:21]-m*v*v;
               ll y=32*k*X-m*v*x[j];
               if(u*z<y*y)return;
            }
            if(R.test(f)&&!S.apply(f,true))rows.push_back({x,a,b,n,PS::size(mask),mask,c});
            return;
        }
        const auto& r=G.A[14+j];
        U y=-a*r[21]-b*r[22];
        for(int h=j+1;h<7;h++)y-=r[14+h]*x[h];
        U d=r[14+j];if(y&(d-1))return;
        int delta=M/d,z=(y&(M-1))/d;
        if(!z){x[j]=0;rec(j-1,mask);}
        int m=mask|(1<<j),w=PS::size(m);
        if(w*a*a>B.lim[21]||w*b*b>B.lim[22])return;
        for(int h=j+1;h<7;h++)if(w*x[h]*x[h]>B.lim[14+h])return;
        int hi=isqrt(B.lim[14+j]/w),lo=PS::size(mask)<w?1:-hi;
        for(int t=lo+rem2(z-lo,delta);t<=hi;t+=delta)if(t){
            x[j]=t;rec(j-1,m);
        }
    }
};
Z invert(Z z,int n){
   z=z.divide(n/4);
   for(int j=0;j<n%4;j++)z=(z*Z{1,1,1,1}).divide(1);
   return z;
}
struct Coset{
   Mat c{},i{};
   Coset(Mat m,int n){
      for(int g=0;g<8;g++){c[g]=invert(m[g],n);i[g]=c[g].inv();}
   }
   Z get(int j,int h)const{return i[j]*c[j^h];}
};
constexpr int tlen=46;
using VV46=RowU<tlen>;
constexpr int modulus=2048;
VV46 vec(const Orbit& y){
   VV46 v{};
   int a=y.a/16,b=y.b/16;
   assert(y.a%16==0&&y.b%16==0);
   v[0]=y.size*a*a;v[1]=y.size*b*b;
   v[2]=y.size*a*y.x[2];v[3]=y.size*b*y.x[1];
   Coset f(y.c,y.n);
   int e=4;
   for(int h=1;h<8;h++){
      Z r{},s{},x{},z{};
      for(int g=0;g<8;g++){
          auto w=f.get(g,h);r=r+w;s=s+w*sign(7,g);
          x=x+w*w;z=z+w*w*sign(7,g);
      }
      for(int l=0;l<2;l++){
         auto j=l?x:r,k=l?z:s;
         int m=l?1:2;
         assert((j.a|k.b)%(8/y.size)==0);
         v[e++]=(j.a/(8/y.size))*(a*a+b*b)*m;
         v[e++]=(j.a/(8/y.size))*(a*a-b*b)*m;
         v[e++]=(k.b/(8/y.size))*2*a*b*m;
      }
   }
   return v;
}
VV46 need(const Rows&t){
   auto c=t.S.C;
   for(auto&z:c)z=z.divide(11);
   Coset f(c,2);VV46 v{};
   v[0]=t.B.lim[21]/256;v[1]=t.B.lim[22]/256;
   v[2]=2*t.B.b2*(t.S.a[62]/2048);
   v[3]=2*t.B.b5*(t.S.a[61]/2048);
   int d=4;
   for(int h=1;h<8;h++){
      for(int l=0;l<2;l++){
          Z a{},b{};
          for(int g=0;g<8;g++){
             auto w=f.get(g,h);if(l)w=w*w;
             int x=t.B.b2/4*sign(2,g),y=t.B.b5/4*sign(5,g);
             int u=32*(g==0)-x-y,v=32*(g==1)-x+y;
             a=a-w*(u*u);b=b-w*(u*v);
             if(!g&&l)a=a+w*1024;
          }
          int m=l?1:2;
          v[d++]=m*a.a;v[d++]=m*b.a;v[d++]=m*a.b;
          assert(((a.b-a.d)|a.c|b.b|b.c|b.d)%((l?2:1)*1024)==0);
      }
   }
   return v;
}
VV46 sub(const VV46&a,const VV46&b){VV46 z{};for(int i=0;i<tlen;i++)z[i]=(a[i]-b[i])&(modulus-1);return z;}
VV46 addv(const VV46&a,const VV46&b){VV46 z{};for(int i=0;i<tlen;i++)z[i]=(a[i]+b[i])&(modulus-1);return z;}
int si(int x){return ((x+1024)&2047)-1024;}
struct Node{
 VV46 v{};
 array<int,7> e{};
 vector<int> ix;
};
namespace glob{
using namespace six120;
using four120::Space;
struct Colour{
    int signature=-1,code=-1;
};
map<pair<F,int>,Colour> cache;
Colour colour(F z,int n){
    // The omitted power of rho must be totally positive for this signature test.
    assert(n%2==0);
    z=normal(z,16);
    auto [it,fresh]=cache.try_emplace({z,n});
    if(fresh){
       auto& c=six120::C;
       for(int t:c.coarse[pack3(z)]){
           auto& b=c.masks[t];
           auto w=normal(mul(z,b.inv,16),16);
           auto h=c.H.find(pack4(w));if(h==c.H.end())continue;
           assert(h->second.size()==1&&it->second.signature==-1);
           int s=8;
           for(int k=0;k<8;k++){
               bool ok=true;
               for(int g=0;g<8;g++)
                   if((((b.sig>>g)^b.sig)&1)!=(sign(k,g)<0))ok=false;
               if(ok)s=k;
           }
           bool ind=s==0;
           if(!c.good(z,n,ind))continue;
           auto a=h->second.front().first;
           F u=mododd(prod(prod(a,b.a),powodd(rho,3*n,3)),3);
           int code=10000;
           for(int g=0;g<8;g++){
               int m=0;
               for(int x:normalodd(act(g,u),3))m=3*m+x;
               code=min(code,m);
           }
           it->second={s,2*code+(t&1)};
       }
    }
    return it->second;
}

int jet(F x,int h){
    auto r=radical(x);
    for(int k=0;k<8;k++)if(eta[k]==h)return r[k];
    assert(false);return -1;
}
// Test g(h(p_Z))/c_Z and R_h(p_Z) at each position. Reduce mod 16,32. 
struct Op{
    int mask,n,span;set<int> signs;
    array<int,8> part{};
    vector<pair<F,int>> zs;
    Op(const Basis&E,int mask,int n):mask(mask),n(n),span(0){
      auto e=E;for(auto&x:e)x=2*x;
      auto w=kernel(e,mask);for(int k=0;k<n;k++)cut(w);
      Slice A(w,n);
      A.each([&](F z){
         if(six120::C.good(z,n,mask==255)&&(mask!=255||wave120::colour(z).code!=3)){
               int k=colour(z,n).signature;
               assert(k>=0&&k<8);
               signs.insert(k);
               zs.emplace_back(residue(z,16),k);
            }
         return false;
      });
      set<int> used;
      for(int g=0;g<8;g++)if(sign(7,g)>0||mask==255){
        int key=0;
        if(mask==255)key=g;
        else for(int k=1;k<8;k++)if((mask>>k&1)&&sign(k^2,g)<0)key|=1<<k;
        if(used.insert(key).second)part[span++]=g;
      }
    }
};
map<tuple<Basis,int,int>,Op> ops;
const Op& op(const Basis&E,int mask,int n){
   return ops.try_emplace({E,mask,n},E,mask,n).first->second;
}
using Code=array<int,8>;
struct Raw{
   Code p{},v{},r{},s{};
   int a,b;
   Code get(int k)const{
      Code y{};
      for(int j=0;j<8;j++)y[j]=rem2(k*p[j]+k*k*v[j]+r[j]+s[j],32);
      y[0]=rem2(k*a,32);y[1]=rem2(k*b,32);
      return y;
   }
};
F actratio(int g,int n){
  return power(half(prod(act(g,rho),invrho)),n,16);
}
struct Lists{
   using List=vector<Code>;
   struct Cmp{
      bool operator()(const pair<int,Mat>&a,const pair<int,Mat>&b)const{
         return a.first!=b.first?a.first<b.first:memcmp(&a.second,&b.second,sizeof(Mat))<0;
      }
   };
   map<pair<int,Mat>,List,Cmp> ready;
   Basis E;
   explicit Lists(Basis w):E(w){}
   List calc(const Op&o,Mat c,int sig){
      bool ind=o.mask==255;
      int t=o.n==2?1:2;
      F iv[8]{},rp[8]{};
      for(int g=0;g<8;g++){
         F x=Space::cv(c[g]);
         for(int k=0;k<o.n;k++)x=divide(x);
         assert(res(x)==1);iv[g]=power(residue(x,16),95,16);
         rp[g]=actratio(g,o.n);
      }
      // Six fixed linear combinations of the moment equations modulo 32.
      static const auto mult=[](){
          array<array<array<array<array<int,8>,8>,2>,8>,4> m{};
          unsigned k=135201;
          for(auto&a:m)for(auto&b:a)for(auto&c:b)for(auto&d:c)for(int&e:d){k=1664525*k+1013904223;e=k>>27;}
          return m;
      }();
      set<Code> ret;
      for(auto [z,sg]:o.zs){
         if(sig&&sig!=sg)continue;
         Raw v;auto f=times2(power(rho,o.n,64),z,64);
         v.a=(ind?-6:o.span*t/2)*jet(f,2);v.b=(ind?-2:o.span*t/2)*jet(f,5);
         F ag[8]{};for(int g=0;g<8;g++)ag[g]=times2(rp[g],act(g,z),16);
         for(int h=0;h<8;h++){
            F sum[4][2]{};
            for(int j=0;j<o.span;j++)for(int l=0;l<2;l++){
               int g=o.part[j]^l;int d=ind?4*(g==l?9:sign(7,g^l)>0?1:0)+(sign(7,g^l)<0):t*t;
               F a=times2(ag[g^h],iv[g],16),b=times2(ag[g^h],power(ag[g],95,16),16);
               sum[0][l]=sum[0][l]+2*d*a;sum[1][l]=sum[1][l]+d*times2(a,a,32);
               sum[2][l]=sum[2][l]+2*d*b;sum[3][l]=sum[3][l]+d*times2(b,b,32);
            }
            for(int i=0;i<4;i++)for(int l=0;l<2;l++){
               auto&r=i==0?v.p:i==1?v.v:i==2?v.r:v.s;
               for(int j=2;j<8;j++)for(int y=0;y<8;y++)
                   r[j]+=mult[i][h][l][j][y]*(sum[i][l][y]&31);
            }
         }
         for(int i=1;i<16;i+=2)ret.insert(v.get(i));
      }
      return {ret.begin(),ret.end()};
   }
   const List& get(int m,int n,Mat c,int sig=0){
      auto[it,a]=ready.try_emplace({m+256*n+4096*sig,c});
      if(a)it->second=calc(op(E,m,n),c,sig);
      return it->second;
   }
};
Code plusc(Code a,Code b){for(int i=0;i<8;i++)a[i]=(a[i]+b[i])&31;return a;}
Code minusc(Code a){for(auto& x:a)x=(-x)&31;return a;}
vector<Code> pairs(const vector<Code>&a,const vector<Code>&b){
    if(b.empty())return {};
    set<Code> x;for(auto&v:a)for(auto&w:b)x.insert(plusc(v,w));return {x.begin(),x.end()};
}
bool join(const vector<Code>&a,const vector<Code>&b,const vector<Code>&c){
    if(a.empty()||b.empty()||c.empty())return false;
    if(a.size()>b.size())return join(b,a,c);
    if(b.size()>c.size())return join(a,c,b);
    for(auto&v:a)for(auto&w:b)if(binary_search(c.begin(),c.end(),minusc(plusc(v,w))))return true;
    return false;
}
bool test(Lists& l,const Rows&t,const vector<int>&ids){
   Mat m=t.S.C;for(auto&z:m)z=z.divide(11);
   const auto&goal=l.get(255,2,m);
   vector<const Orbit*> a,b;
   for(auto i:ids){auto& y=t.rows[i];(y.n==2?a:b).push_back(&y);}
   vector<Code> p,q;
   if(a.size()==2){
      auto&x=l.get(102,2,a[0]->c);auto&y=l.get(102,2,a[1]->c);
      p=pairs(x,y);
   }
   if(a.size()==1||a[0]->x==a[1]->x){
      auto&x=l.get(254,2,a[0]->c);p.insert(p.end(),x.begin(),x.end());
      sort(p.begin(),p.end());
   }
   if(b.size()==2)for(int sig:{2,5}){
      auto x=pairs(l.get(36,6,b[0]->c,sig),l.get(36,6,b[1]->c,sig));
      q.insert(q.end(),x.begin(),x.end());
   }
   if(b.size()==1||b[0]->x==b[1]->x)for(int z:{102,60,164}){
      if((b[0]->mask&8)&&z!=102)continue;
      if((b[0]->mask&64)&&z!=60)continue;
      auto&x=l.get(z,6,b[0]->c);q.insert(q.end(),x.begin(),x.end());
   }
   sort(q.begin(),q.end());
   return join(goal,p,q);
}
int signature2(const Basis&E){
   set<int> signs;
   for(int k:{36,60,102,164,254}){
      const auto& x=op(E,k,2).signs;
      if(k!=102&&k!=254)assert(x.empty());
      signs.insert(x.begin(),x.end());
   }
   assert(signs.size()==1&&(*signs.begin()==2||*signs.begin()==5));
   for(int k:{36,60,102,164})
      for(int g:op(E,k,6).signs)
         assert(g==2||g==5||(k==164&&g==7));
   return *signs.begin();
}
}
struct Fit{
  int work=0,lim=400000;
  const Rows&t;
  VV46 goal;
  vector<Node> pure[2],mixed;
  map<VV46,vector<Node>> pool[2];
  map<array<int,2>,vector<const VV46*>> bypair[2];
  int full=0;
  bool sixteen=false;
  vector<vector<int>> fits;
  explicit Fit(const Rows&t):t(t),goal(need(t)){}
  void run(){
   for(auto&y:t.rows){
     Node a;
     a.v=addv({},vec(y));a.ix={int(&y-t.rows.data())};
     for(int j=0;j<7;j++)a.e[j]=y.size*y.x[j]*y.x[j];
     if(!a.v[0]||!a.v[1])pure[!a.v[0]].push_back(a);else mixed.push_back(a);
   }
   goal=addv({},goal);
   for(int l:{0,1}){
      form({},l,0);
      for(auto&g:pool[l])bypair[l][{int(g.first[l]),int(g.first[l+2])}].push_back(&g.first);
      if(work>lim)return;
   }
   rec({},0);
  }
  bool join(const Node&a,const Node&b,Node&c){
    if(a.v[0]+b.v[0]>goal[0]||a.v[1]+b.v[1]>goal[1])return false;
    for(int l=0;l<7;l++){
       c.e[l]=a.e[l]+b.e[l];if(c.e[l]>t.B.lim[14+l])return false;
    }
    c.v=addv(a.v,b.v);
    for(int l=0;l<2;l++){
       int r=si(goal[2+l]-c.v[2+l]);
       int j=2-l;
       if((t.B.lim[14+j]-c.e[j])*(goal[l]-c.v[l])<r*r)return false;
    }
    c.ix=a.ix;c.ix.insert(c.ix.end(),b.ix.begin(),b.ix.end());
    return true;
  }
  void form(const Node& a,int l,int pos){
     ++work;pool[l][a.v].push_back(a);
     for(int i=pos;i<int(pure[l].size());i++){
        Node c;if(join(a,pure[l][i],c))form(c,l,i);
        if(work>lim)return;
     }
  }
  virtual void save(const Node&a){
    ++full;
    int half_count=0,whole_count=0;
    for(int j:a.ix){
       const auto& y=t.rows[j];
       assert(y.a==y.b);
       if(y.a==32){
          assert(y.n==2&&y.size%4==0);
          half_count+=y.size;
       }else{
          assert(y.a==64&&y.n==6);
          whole_count+=y.size;
       }
    }
    assert(half_count+4*whole_count==24);
    assert(half_count==0||half_count==8||half_count==16);
    if(half_count==16)sixteen=true;
    if(half_count==8){
       for(int j:a.ix){
          const auto& y=t.rows[j];
          if(y.a==32)assert(y.mask==7||y.mask==15||y.mask==71||y.mask==79);
          else assert(y.mask==6||y.mask==14||y.mask==70);
       }
       fits.push_back(a.ix);
    }
  }
  void match(const Node&m){
     auto a=sub(goal,m.v);
     auto ia=bypair[0].find({int(a[0]),int(a[2])});
     if(ia==bypair[0].end())return;
     auto ib=bypair[1].find({int(a[1]),int(a[3])});
     if(ib==bypair[1].end())return;
     int k=ia->second.size()>ib->second.size();
     for(auto q:k?ib->second:ia->second){
        ++work;
        auto d=pool[k^1].find(sub(a,*q));
        if(d==pool[k^1].end())continue;
        for(auto&v:pool[k].at(*q)){
           Node c;if(!join(m,v,c))continue;
           for(auto&w:d->second){
               Node g;if(join(c,w,g))save(g);
               if(++work>lim)return;
           }
        }
     }
  }
  void rec(const Node& a,int pos){
     if(++work>lim)return;
     match(a);
     for(int i=pos;i<int(mixed.size());i++){
         Node c;if(join(a,mixed[i],c))rec(c,i);
         if(work>lim)return;
     }
  }
};
struct Search{
   map<Basis,glob::Lists> lists;
   map<int,G23> C;
   set<pair<int,int>> params;
   int all=0,first=0,second=0,total=0,at2=0,at5=0,cut=0,kept=0,final_count=0;
   set<int> orders,projections,small;
   set<Basis> allLattices;
   set<Basis> E;
   bool check(const Entry&r,const Basis&o,Vac& v){
      if(r.u[46]!=49152||r.u[26]||r.u[48]||r.u[50]||r.u[52])return true;
      assert(r.u[25]==0&&r.u[27]==16384&&abs(r.u[62])==16384);
      ++all;
      auto i=C.find(r.id);
      if(i==C.end())i=C.emplace(r.id,common(o)).first;
      Stable S(r.u,2,v);
      FSpace H(5,S);assert(H.lambda()&&H.gamma());
      Rows t(r.u,S,H,i->second,r.E);
      assert(t.div==14&&t.calls<=t.L&&t.B.b2==24&&t.B.b5==8);
      Fit x(t);x.run();assert(x.work<=x.lim);
      first+=!!x.full;
      if(x.sixteen){
         auto&v=glob::op(r.E,254,2).signs;
         for(int k:v)assert(k==2||k==5);
      }
      if(x.fits.empty())return false;
      ++second;total+=x.fits.size();
      auto&l=lists.try_emplace(r.E,r.E).first->second;
      int sig=glob::signature2(r.E);
      if(sig==2){
         ++at2;
         for(auto&f:x.fits)assert(!glob::test(l,t,f));
         return false;
      }
      ++at5;
      if(r.u[62]<0){
         auto p=extra120::profile(r.u);
         int b=p[2],c=p[4];
         assert((p==Profile{32,32-b,b,24-c,c,8,24,32,0,32,0,32,0,-24,32,-8,0}));
         params.insert({b,c});++cut;
         return false;
      }
      ++kept;E.insert(r.E);small.insert(r.position);
      return true;
   }
   void replay(istream&input,ostream&out){
      prepare();six120::C.init();
      for(auto w:basis)for(int k:{2,5})
         assert(!(glob::jet(prod(prod(six120::rho,six120::rho),w),k)&1));
      auto O=basefour::orders(5,2);assert(O.size()==7418);
      Vac v(32,Basis{},Gram(32,Basis{},{}),3);
      Entry r;
      while(r.read(input))if(check(r,O.at(r.id),v)){
         r.write(out);++final_count;orders.insert(r.id);
         projections.insert(r.position);allLattices.insert(r.E);
      }
      assert(input.eof()&&out);
      assert((params==set<pair<int,int>>{{8,12},{12,0},{4,16}}));
      cout<<"Quarter "<<all<<" "<<first<<" "<<second<<" "<<total<<endl;
      cout<<"Signatures "<<at2<<" "<<at5<<" "<<lists.size()<<endl;
      cout<<"Real "<<cut<<" "<<kept<<" "<<small.size()<<" "<<E.size()<<endl;
      cout<<"Left "<<final_count<<" "<<projections.size()<<" "<<orders.size()<<" "<<allLattices.size()<<endl;
   }
};
}
#ifndef OCTMULTIQUARTER_INCLUDE
int main(int argc,char**argv){
   assert(argc==3);
   ifstream f(argv[1]);assert(f);
   ofstream g(argv[2]);assert(g);
   quarter120::Search s;
   s.replay(f,g);
}
#endif
