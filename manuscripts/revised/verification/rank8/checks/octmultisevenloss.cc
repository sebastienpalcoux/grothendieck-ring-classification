// Primitive-level losses at valuation seven.
#define OCTMULTISEVENLEAD_INCLUDE
#include "octmultisevenlead.cc"
namespace sevenloss120 {
using namespace sevenlead120;

// Triangular parity equations through order 32.
struct Loss {
 static constexpr int N=25,m=8192;
 using Row=RowU<N>;
 Tri<N> T{m};
 void vanish(int i){Row w{};w[i]=1;T.add(w);}
 void eq(int i,int j,int l,int a=-1,int b=0){
   Row w{};w[i]=1;w[j]=l;if(a>=0)w[a]=b;T.add(w);
 }
 // Rows x,z, fourth at 12,60 and eighth at 8,40,24,120, fourth at 5
 // 21 N60,22 8th at 60, 23 M5, 24 8th at5.
    void parity(const Basis&A,const Basis&E){
        // Nonzero coefficient vectors of the rotations. The others vanish.
        Row K[4][4][7]{};
        for(int i=0;i<7;i++){
            K[0][0][i][i]=K[1][0][i][7+i]=1;
            if(i==6)K[2][0][i][20]=1;else if(i<2)K[2][1][i][14+i]=1;
            else if(i<6){
                K[3][1][i][14+i]=1;
                K[3][3][i][14+i]=i<4?U(-1):1;
            }
        }
        K[2][0][1][21]=1;K[3][2][1][22]=1;K[2][1][6][23]=1;K[3][0][6][24]=1;
        for(int d=0;d<=3;d++)for(int l=0;l<4;l++)for(auto b:D0){
            Row u{};
            for(int i=0;i<7;i++)for(int k=0;k<N;k++)
                u[k]+=K[d][l][i][k]*U(b[i])*(m/8);
            T.add(u);
        }
        static auto R=lens::highmaps();
        for(auto b:E)for(auto&L:R){
            Row u{};
            for(int i=0;i<8;i++)for(int k=0;k<7;k++)
                u[k]+=U(b[i])*U(L[i][k])*(m/256);
            T.add(u);
        }
        for(auto a:A)for(int h=0;h<8;h++){
            F b=residue(act(h,a),m),X[6][2]{};
            for(int j=0;j<=5;j++){
                for(int r=0;r<2;r++){
                    F v{};for(int i=0;i<8;i++)v=v+b[i]*R[r][i];
                    X[j][r]=residue(v,m);
                }
                b=residue(act(5,times2(b,b,m)),m);
            }
            for(int d=0;d<=5;d++)for(int l=0;l<(1<<max(0,d-1));l++)for(int r=0;r<2;r++){
                Row u{};
                for(int j=0;j<=min(d,3);j++){
                    int q=1<<max(j-1,0);
                    int s=(j<d&&(j==0||!(l&q)))?-1:1;
                    for(int i=0;i<7;i++)for(int k=0;k<N;k++)
                        u[k]+=K[j][l%q][i][k]*U(X[d-j][r][i])*q*U(s)*(32>>d);
                }
                T.add(u);
            }
        }
        T.reduce();
    }
 void known(const LowRecord&r,const Signed&a){
    F b=mass(r);auto&p=r.p;
    for(int i=0;i<6;i++){
       int d=(i==1?p[2]/2048:0),m=32-d-b[i],x=a.xy[i],y=a.xy[i+6];
       if(!b[i])vanish(7+i);
       if(i==1){
          if(m&&m==abs(x))eq(22,15,2,1,-8*signum(x));
          if(b[i]&&b[i]==abs(y))eq(22,15,-2,8,-4*signum(y));
          if(!b[i])eq(22,15,-2);
          if(2*p[2]==abs(p[15]))eq(22,21,2*signum(p[15]));
       }else{
          if(!b[i])vanish(14+i);
          if(b[i]&&b[i]==abs(y))eq(14+i,7+i,2*signum(y));
          if(m&&m==abs(x))eq(14+i,i,-4*signum(x));
       }
    }
    if(!p[7]){
      vanish(13);vanish(20);vanish(23);vanish(24);
    }else{
      assert(p[1]==p[7]&&p[7]+p[9]==65536&&abs(p[16])==p[1]);
      eq(20,13,-1);eq(23,20,signum(p[16]));eq(24,20,-2);
    }
 }
 int val(Row w)const{
    for(int i=9;i>0;i--){auto v=w;for(auto&t:v)t*=m>>i;auto A=T;if(!A.add(v))return i;}
    return 0;
 }
 int at(int i)const{Row w{};w[i]=1;return val(w);}
};
struct Pattern{
  F b{},X{},Y{},xn{},tn{},xt{};
  Mat C{};
  int h=0,w;
  static int idx(int i){return i==6?24:i==1?22:14+i;}
  static int mult(int i){return i==6?2:1;}
  Pattern(const LowRecord&r,const Signed&a,int w):X(mirror120::column(r,a)),w(w){
     auto&p=r.p;
     auto v=mass(r);b=v;b[0]=0;b[1]=p[2]/2048;b[6]=p[1]/2048;
     for(int i=0;i<6;i++){Y[i]=a.xy[6+i];xn[i]=8*(32*(32-v[i]-(i==1?b[1]:0))-X[i]*X[i]);}
     xn[6]=2*32*(32-p[7]/2048+p[9]/2048+2*X[6])-8*X[6]*X[6];
     for(int i=0;i<7;i++){tn[i]=b[i]*(32-b[i])/8;xt[i]=b[i]*X[i];}
     C=local_row(X);for(auto y:C)assert(PS::sval(y)==0);
     int m=0;for(int g=0;g<8;g++){
        int z=0,k=128;
        for(int i=0;i<7;i++)if(b[i]){z|=sign(label[i],g)<0?1:2;k+=b[i]/4*sign(label[i],g);}
        m=max(m,5-ord2(k));if(z!=3&&g)h|=1<<g;
     }
     assert(m==(p[1]?4:3));
  }
  Loss::Row sum(int g)const{
      Loss::Row r{};for(int i=1;i<7;i++)if(b[i])r[idx(i)]=sign(label[i],g)*mult(i);
      return r;
  }
  void tighten(Loss&u,int du=0)const{
    for(int g=0;g<8;g++)for(int h1=1;h1<8;h1++)if(h>>h1&1){
       int z=g^h1;if(z<=g)continue;
       array<Loss::Row,4> eq{};
       for(int i=0;i<7;i++){
          Z v{},y{};
          for(int k=0;k<4;k++){
            v=v+four120::root[k]*U(D0[(g&4)+k][i]);
            y=y+four120::root[k]*U(D0[(z&4)+k][i]);
          }
          auto p=v.shift(g)*C[z]-y.shift(z)*C[g];
          int j=0;for(U t:{p.a,p.b,p.c,p.d})eq[j++][i]=t*(Loss::m>>(w+3));
       }
       for(auto&r:eq)u.T.add(r);
    }
    if(du)for(int g=0;g<8;g++){auto r=sum(g);for(auto&b:r)b*=Loss::m>>(9-du);u.T.add(r);}
  }
};

// Signed groups projected onto the active modes and x.
struct XRows{
  static constexpr int m=Loss::m,N=Loss::N;
  const Pattern&P;
  int q;
  vector<Datum> rows;
  Tri<N> T{m};
  Datum a;
  int s;
  F lim{};
  XRows(const Pattern&P,int q=2):P(P),q(q){}
  void generate(const Loss&u){
      int l=label[q];
      for(int k=0;k<8;k++){
         int m=0;
         for(int i=1;i<8;i++)if(sign(i^l,k)>0)m|=1<<i;
         begin(u,m,k?4:8);
      }
      begin(u,1<<l,2);
      for(int k=1;k<8;k++)begin(u,(1<<l)|(1<<k),k==l?1:2);
  }
  static constexpr int v[25]={13,7,8,9,10,11,12,14,15,20,21,23,6,5,4,3,2,1,0,24,19,18,17,16,22};
  void begin(Loss u,int h,int d){
      s=d;a.mask=h;a.s=d;
      for(int i=0;i<7;i++){
         if(!(h>>label[i]&1)){
            for(int j=0;j<3;j++)u.vanish(i+7*j);
            if(i==6){u.vanish(23);u.vanish(24);}
            if(i==1){u.vanish(21);u.vanish(22);}
         }
         assert(P.xn[i]>=0);
         lim[i]=isqrt(P.xn[i]/s);
      }
      Tri<N> R(m);
      for(auto&r:u.T.A){
          Loss::Row z{};for(int i=0;i<N;i++)z[i]=r[v[i]];R.add(z);
      }
      R.reduce();T=R;rec(N-1);
  }
  bool orbit(bool only){
    for(int g=1;g<8;g++){
       int z=0;
       for(int i=1;i<7;i++)if(a.t[i]&&sign(label[i]^label[q],g)<0){z=a.t[i];break;}
       if(z<0)return false;
       if(z||only)continue;
       for(int i=0;i<7;i++)if(a.x[i]&&sign(label[i]^label[q],g)<0){
          if(a.x[i]>0)return false;break;
       }
    }
    return true;
  }
  int nmax=28;
  array<U,N> vals{};
  void rec(int j){
     if(j==18){
        if(!a.t[q]||!orbit(true))return;
        nmax=28;
        for(int g=0;g<8;g++){
           int v=0;for(int i=1;i<7;i++)v+=a.t[i]*sign(g,label[i]);
           if(v)nmax=min(nmax,4*(3+ord2(abs(v))));
        }
     }
     if(j==11){
        if(!orbit(false))return;
        auto c=local_row(a.x);int n=PS::sval(c[0]);
        if(n>=nmax||PS::sval(c[4])!=n)return;
        a.n=n;rows.push_back(a);return;
     }
     auto&r=T.A[j];U x=0;
     for(int i=j+1;i<N;i++)x-=r[i]*vals[i];
     x&=m-1;if(x%r[j])return;
     int step=m/r[j],t=x/r[j];
     if(j>=19){
       int i=25-j,L=isqrt(P.tn[i]/s),A=32/Pattern::mult(i);
       assert(v[j]==Pattern::idx(i));
       for(int v=(q==i?1:-L);v<=L;v++)if((A*v-t)%step==0){
           a.t[i]=v;vals[j]=U(A*v);rec(j-1);
       }
       return;
     }
     int i=18-j,L=lim[i];
     for(int v=-L+rem2(t+L,step);v<=L;v+=step){
        int y=a.t[i];
        if(i>=1){
           int z=P.xt[i]-s*v*y;
           if((P.tn[i]-s*y*y)*(P.xn[i]-s*v*v)<z*z)continue;
        }
        a.x[i]=v;vals[j]=U(v);rec(j-1);
     }
  }
};
bool frob(const Datum&d,const Pattern&t,int n=4){
 auto a=local_row(d.x);Mat c{};
 for(int g=0;g<8;g++)c[g]=four120::Pair::shrink(a[g],d.n);
 auto u=t.C[0].inv();
 for(int k=0;k<8;k++)for(int i=0;i<8;i++)if(PS::sval(c[k^i]-c[k]*t.C[i]*u)<n)return false;
 return true;
}

// Global residues to precision two on the column support.
struct Weak:Signature{

  Weak(const Basis&E):Signature(E){}
  const map<F,array<int,2>>& all(int n,int mask){
      auto[it,fresh]=data.try_emplace({n,mask});
      auto&M=it->second;if(!fresh)return M;
      auto R=kernel(W,mask);for(int i=0;i<n;i++)cut(R);
      assert(n%2==0&&n<=20);
      F v=power(rho,n,1024);
      for(int&r:v)r>>=n/4;
      if(n%4)v=half(prod(r2(),v));
      auto emit=[&](F z){
         z=residue(z,16);auto y=times2(v,z,2);
         for(int h=1;h<8;h++){
            auto k=sign(h,4)*((n%4)?sign(h,2):1);
            if(residue(act(h,y)-k*y,2)!=F{})return false;
         }
         if(!six120::C.good(z,n,false))return false;
         int k=1<<tagk(z,n);
         M[y][0]|=k;if(z3.count(code(z,n,false)))M[y][1]|=k;
         return false;
      };
      if(R.size()==1){if(res(R[0])==1)emit(R[0]);return M;}
      Slice S(R,n);S.each(emit);return M;
  }
  array<int,2> test(const Datum&d,const Pattern&t){
      auto&M=all(d.n,d.mask);if(M.empty())return {};
      auto c=pc6(local_row(d.x)[0],d.n);
      auto u=times2(c,threefinish120::convert(t.C[0].inv()),2);
      array<int,2> h{};
      for(auto b:beta){
        auto p=times2(u,b,2);
        if(M.count(p))for(int i=0;i<2;i++)h[i]|=M.at(p)[i];
      }
      return h;
  }
};

// Weighted tests at 0,1,2,3 and ordered multiset matching.
struct Totals{
 F tn,xn,xt;
 explicit Totals(const Pattern&t):tn(t.tn),xn(t.xn),xt(t.xt){}
 bool cut(const Datum&d){
    for(int i=0;i<7;i++){
       int x=d.x[i],u=d.t[i],s=d.s;
       tn[i]-=s*u*u;xn[i]-=s*x*x;xt[i]-=s*u*x;
       if(tn[i]<0||xn[i]<0||tn[i]*xn[i]<xt[i]*xt[i])return false;
    }
    return true;
 }
};

struct Tests{
   int q;
   int a=0;
   int L=0;
   int red=0;
   F b{},wa{};
   Mat C{};
   Tests(const Pattern&P,int q):q(q),b(P.b),C(P.C){
       for(int g=0;g<8;g++){
          bool ok=true;
          for(int i=1;i<7;i++)if(b[i]&&i!=q&&sign(g,label[i]^label[q])>0)ok=false;
          if(ok){wa[0]=1;wa[g]=sign(g,label[q]);L=2;break;}
       }
       if(!L){for(int g:{0,1,2,3})wa[g]=sign(g,label[q]);L=4;}
       red=4/L;
   }
   static constexpr int K=35*4*4;
   sevencontact120::Key calc(const Mat&C,int n,const array<F,4>&W,int r)const{
      static const auto table=[](){
         array<uint64_t,K>H{};U a=204859;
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
      int k=0;sevencontact120::Key ret;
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
               if(p)ret=ret+sevencontact120::Key{table[k]}*p;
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
         array<uint64_t,4*(ML*(ML+1)/2+ML)>H{};U a=23415;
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
            if(t)ret=ret+sevencontact120::Key{sec[z]}*t;
            ++z;
         }
      }
      assert(k==K);return ret;
   }
   sevencontact120::Key item(const Datum&z)const{
      array<F,4>W{};
      int j=0;
      for(int r:{0,1,2,3}){
         for(int g=0;g<8;g++)for(int i=1;i<7;i++){
            W[j][g]+=sign(label[q],g)*z.t[q]*sign(label[i],r^g)*z.t[i];
         }
         ++j;
      }
      return calc(local_row(z.x),z.n,W,8/z.s);
   }
   sevencontact120::Key goal()const{
      array<F,4>W{};int j=0;
      for(int r:{0,1,2,3}){
         for(int g=0;g<8;g++){
           int u=(16/L)*wa[g]-b[q]/8*sign(label[q],g);
           int v=16*(g==r);
           for(int i=1;i<7;i++)v-=b[i]/8*sign(label[i],g^r);
           W[j][g]=-u*v;
         }
         ++j;
      }
      return calc(C,0,W,1);
   }
};
struct Choice {
 const Pattern&t;
 const XRows&B;
 const vector<array<int,2>>& m;
 vector<int> weight;
 vector<sevencontact120::Key> keys;
 vector<bool> done;
 sevencontact120::Key goal;
 Tests T;
 const vector<Datum>&R;
 bool complete=true;
 int q;
 ll visits=0,checks=0,choices=0,full=0,match=0,pass=0;
 Choice(const Pattern&t,const XRows&B,const vector<array<int,2>>& m):t(t),B(B),m(m),T(t,B.q),R(B.rows),q(B.q){
    for(auto&d:R)weight.push_back(d.s*d.t[q]*d.t[q]);
    keys.resize(m.size());done.resize(m.size());goal=T.goal();assert(T.L==2);
 }
 sevencontact120::Key code(int i){
    if(!done[i])keys[i]=T.item(R[i]),done[i]=true;
    return keys[i];
 }
 struct Part{
    sevencontact120::Key cost;
    array<int,8> v{};
    int len=0;
    int first()const{return len?v[0]:9999999;}
    int last()const{return len?v[len-1]:0;}
 };
 vector<Part> bucket[17];
 unordered_multimap<uint64_t,int> index[17];
 vector<int> items;
 int n;
 ll cap=400000000;
 void rec(int l,int k,Totals x,Part p){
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
       Totals x(t);if(!x.cut(R[u]))continue;
       auto key=goal-code(u);
       if(!n){if(m[u][1]==(1<<label[q]))continue;if(!key.z&&fn(Path{u}))return true;continue;}
       items.clear();
       bool enforce=m[u][1]==(1<<label[q]);
       int need=enforce?R[u].s*R[u].t[q]:0;
       for(int i=0;i<int(m.size());i++){
           if(weight[i]>n)continue;
           if(need>n)continue;
           if(need==n&&(!(m[i][0]&(1+(1<<label[q])))||R[i].t[q]!=1))continue;
           Totals y=x;if(!y.cut(R[i]))continue;items.push_back(i);
       }
       rec(0,0,x,{});
       if(!complete)return false;
       for(int i:items){
           sevencontact120::Key target=key-code(i);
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

// Affine spans modulo 64 for simultaneous global tests.
struct Angles{
   Basis W;
   map<pair<int,int>,map<F,Bundle>> cache;
   Angles(const Basis&E):W(doubled(E)){}
   const map<F,Bundle>&get(int n,int mask){
      auto[it,fresh]=cache.try_emplace({n,mask});auto&M=it->second;
      if(!fresh)return M;
      auto R=kernel(W,mask);for(int i=0;i<n;i++)cut(R);
      bool ind=mask==255;
      F v=power(half(power(rho,4,256)),n/4,128);

      if(n%4)v=times2(v,half(prod(r2(),power(rho,2,256))),128);assert(!(n%2));
      v=residue(v,128);
      int cut0=16;
      vector<F> H;
      auto emit=[&](F z){
         z=residue(z,128);auto y=times2(v,z,128);
         for(int h=0;h<8;h++){
            if(residue(act(h,y)-y,2)!=F{})return false;
         }
         if(cut0==16&&!six120::C.good(residue(z,16),n,ind))return false;
         M[residue(y,2)].add(y,H);return false;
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
template<int K>struct Match{
  using Row=RowU<K>;
  struct Corner{
     Row target{};
     vector<Row> free;

  };
  Angles&A;const Pattern&t;const XRows&B;
  int q;
  Tests T;
  struct Local{
      int n,s,m,b;
      Mat c{};
      F M[8]{},U[8]{};
      F W[4]{};
      int score=0;
      Local(const Match&X,const Datum*d){
         auto&t=X.t;int q=X.q;auto&A=X.T;assert(A.L==2);
         n=d?d->n:0;s=d?d->s:8;m=d?d->mask:255;b=d?d->t[q]/2:-t.b[q]/16;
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
           for(int r:{0,1,2,3}){
              int z=0;
              if(d){
                 for(int j=1;j<7;j++)z+=sign(label[j],g^r)*d->t[j];
                 assert(!(z%2));z=z/2*b*sign(label[q],g);if(s==2&&__builtin_popcount(unsigned(m))==1)z*=2;
              }else{
                 z=16*(g==r);
                 for(int j=1;j<7;j++)z-=t.b[j]/8*sign(label[j],g^r);
                 assert(!(z%2));z=z/2*(4*A.wa[g]-t.b[q]/16*sign(label[q],g));if(g==r&&A.wa[g])z-=32*A.wa[g];
              }
              W[i++][g]=z;
           }
         }
      }
      Row eval(const Jet&jt,int q,bool point){
         int i=find(eta.begin(),eta.end(),label[q])-eta.begin();
         Row v{};v[0]=(score*(1<<(n/4)))*radical(n%4?prod(r2(),jt[0]):jt[0])[i];
         uint32_t state=5737282;
         for(int p=0;p<8;p++){
            F Y[8];
            for(int g=0;g<8;g++){
               F y=act(g,jt[p]);
               if(p==0)y=(n%4?sign(2,g):1)*times2(U[g],y,128);
               if(n%4&&p==3){y=(-1)*y;if(point)y=y-4*::one;}
               if(p==1)y=times2(U[g],times2(U[g],y,128),128);
               if((p==0||p==1)&&point){
                   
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
  Match(Angles&A,const Pattern&t,const XRows&B):A(A),t(t),B(B),q(B.q),T(t,q),C(B.rows.size()),done(B.rows.size()){
     load(nullptr,root);
  }
  void load(const Datum*d,Options&W){
      Local M(*this,d);
      for(auto&[_,b]:A.get(M.n,M.m)){
         F k=times2(M.U[0],b.x[0],2);
         assert(W.emplace(k,M.calc(b,q)).second);
      }
  }
  bool ok(const Path&v){
    for(int i:v){
       if(!done[i]){load(&B.rows[i],C[i]);done[i]=true;}
       if(C[i].empty())return false;
    }
    for(auto&[k,w]:root){
       bool ok=true;auto z=w.target;Tri<K> T(64);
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
// Two signed data sets coincide whenever an actual group is repeated.
// A single product entry at r=0 excludes that case on the final rows.
using Doubles=pair<F,array<int,2>>;
set<Doubles> data(const Basis&E,bool ind,const Mat&c){
    auto W=doubled(E);const int n=ind?0:8;
    auto R=kernel(W,ind?255:60);for(int i=0;i<n;i++)cut(R);
    F v=power(rho,n,1024);for(auto&a:v)a>>=n/4;
    auto H=ind?induction(W):Slice(R,n);
    set<Doubles>A;
    F inv[8];
    for(int g=0;g<8;g++){
        auto x=pc6(c[g],n);inv[g]=power(x,383,64);
        assert(times2(x,inv[g],64)==::one);
    }
    H.each([&](F z){
       z=residue(z,16);auto y=times2(v,z,16);
       if(!six120::C.good(z,n,ind))return false;
       if(!ind&&tagk(z,n)!=2)return false;
       int a=0,b=0;
       for(int g=0;g<8;g++){
           int w=8*(g==0)-sign(g,2)-sign(g,5)-sign(g,7);
           int t=ind?(4*(g<2)-sign(g,2))*w-32*(g==0):-1;
           auto f=times2(act(g,y),inv[g],64);
           a+=t*f[0];b+=t*times2(f,f,64)[0];
       }
       for(int j=1;j<16;j+=2)A.insert({times2(y,inv[0],2),{rem2(j*a,32),rem2(j*j*b,64)}});
       return false;
    });
    return A;
}
void duplicates(const Pattern&t,const Basis&E,const Basis&O,const LowRecord&r,const Signed&a){
    Loss u;u.parity(O,Basis{});u.known(r,a);
    assert(u.at(16)>=6);
    auto I=data(E,true,t.C);
    auto Y=data(E,false,local_row(F{0,0,0,0,-32,0,-8}));
    for(auto z:I)assert(!Y.count(z));
}
using Profile=array<int,17>;
const Profile profileA={0,0,16,16,0,0,16,0,-14,32,0,-16,8,0,0,0,0};
const Profile profileB={0,4,4,16,8,0,0,4,-14,28,4,-16,0,20,0,8,4};

struct Proof{
   Restrict R;
   map<pair<int,Basis>,Loss>S;
   map<int,Weak>D;
   map<int,Angles>M;
   int n=0,kept=0,systems=0;
   ll rows=0,groups=0,contact=0,hits=0,sets=0,cost=0,twins=0;
   void apply(const Basis&O,const LowRecord&r,const Signed&a){
       Pattern t(r,a,3);
       int e=R.get(r,a,t.h,3);assert(e>=0);
       auto E=R.E[e];auto[it,first]=S.try_emplace(make_pair(r.id,E));
       if(first)it->second.parity(O,E);
       auto u=it->second;u.known(r,a);
       t.tighten(u);
       assert(u.val(t.sum(0))>=6||R.get(r,a,t.h,4)<0);
       t.tighten(u,3);
       for(int i:{1,2,5})assert(u.at(t.idx(i))>=6);
       assert((t.C[0]-Z{1}).div(2));
       XRows B(t,2);B.generate(u);
       auto&H=D.try_emplace(e,E).first->second;
       assert(H.z3==set<int>{162});
       vector<array<int,2>> m;
       rows+=B.rows.size();int k=0;
       for(auto&d:B.rows){
          if(!frob(d,t))continue;
          assert(d.n%2==0&&d.n<=20);
          auto h=H.test(d,t);
          if(!h[0])continue;
          assert(!(d.t[1]%2||d.t[2]%2||d.t[5]%2));
          if(d.s==8&&d.n)continue;
          if(h[1])contact++;
          m.push_back(h);
          B.rows[k++]=d;
       }
       B.rows.resize(k);groups+=k;
       Choice T(t,B,m);
       T.cap=40000000;optional<Match<36>> X;
       auto&A=M.try_emplace(e,E).first->second;
       set<Path> U;
       T.search([&](const Path&path){
          ++hits;
          if(!X)X.emplace(A,t,B);
          if(!X->ok(path))return false;
          Path d=path;sort(d.begin(),d.end());
          if(!U.insert(d).second)return false;
          int w=0,x=0;
          for(int i:d)if(m[i][1]){
              auto&z=B.rows.at(i);
              w+=z.s*z.t[2]*z.t[2];x+=z.s*z.t[2]*z.x[2];
          }
          if(w<=16&&x==0)return false;
          assert(d.size()==2);
          int mask=m.at(d.front())[1];
          assert(mask==4||mask==32);
          for(int i:d){
              auto&z=B.rows.at(i);
              assert(m[i][1]==mask&&z.s==4&&z.n==8&&z.mask==60);
              assert(z.t[2]==2&&z.t[5]==0&&z.x[2]==0);
              if(mask==4){
                  assert(z.t[1]==0);
                  assert((z.x==F{0,0,0,0,-32,0,-8}));
              }
          }
          if(mask==32)++cost;
          else{++twins;duplicates(t,E,O,r,a);}
          return false;
       });
       assert(T.complete);
       sets+=U.size();systems+=!U.empty();
   }
   void run(const char*prefix,const char*source,const char*dest){
       low120::init();
       second120::normalizer=prod(global120::generators[4],global120::generators[4]);
       auto L=catalog(prefix);auto O=basefour::orders(5,0);
       ifstream f(source,ios::binary);ofstream out(dest,ios::binary);
       assert(f&&out);Signed a;
       while(a.read(f)){
          ++n;auto&r=L.at(a.pos-1);
          Profile p{};for(int i=0;i<17;i++){
             assert(r.p[i]%2048==0);
             p[i]=(i>14?abs(r.p[i]):r.p[i])/2048;
          }
          if(p==profileB){a.write(out);++kept;continue;}
          assert(p==profileA);
          apply(O.at(r.id),r,a);
       }
       out.close();assert(out&&f.eof()&&n==6516&&kept==3456);
       cout<<"Loss "<<n-kept<<" lattices "<<D.size()<<" remain "<<kept<<endl;
       cout<<"Groups "<<rows<<" "<<groups<<" "<<contact<<endl;
       cout<<"Matches "<<hits<<" "<<sets<<" "<<systems<<endl;
       cout<<"Final "<<cost<<" "<<twins<<endl;
   }
};
}
#ifndef OCTMULTISEVENLOSS_INCLUDE
int main(int argc,char**argv){
    assert(argc==4);sevenloss120::Proof p;p.run(argv[1],argv[2],argv[3]);
}
#endif

