// Four active dyadic modes. C++17 with assertions enabled.
// Input files from octmultisplit and octmultisevenrows, certificate file.
// The Python wrapper checks the numerical bounds in the third file.
#define OCTMULTISCALAR_INCLUDE
#include "octmultiscalar.cc"
namespace twins120{
using namespace partial120;
struct Low : edge120::System{

    void known(const array<int,17>&p){
        int b[]={p[12],p[13],p[3],p[5],p[4],p[6]};
        for(int i=0;i<6;i++)if(!b[i]){vanish(i+7);vanish(i+14);}
        if(!p[7])vanish(20);
        if(p[9]+p[7]==D){Row r{};r[20]=1;r[13]=U(-2);T.add(r);}
        if(p[9]==D)vanish(13);
        int t=(D-p[7]+p[9])/2;
        if(ll(D)*(t+p[8])==2LL*p[8]*p[8])vanish(6);
        // The two Gram equalities below require b_8 = 1/2.
        if(p[3]==D/2&&abs(p[10])==D/2){
            Row r{};r[16]=1;r[2]=U(-4*signum(p[10]));T.add(r);
        }
        if(p[3]==D/2&&abs(p[11])==D/2){
            Row r{};r[16]=1;r[9]=U(2*signum(p[11]));T.add(r);
        }
    }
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
};
using four120::PS;
F mass(const LowRecord&r){auto&p=r.p; F b{};int i=0;for(int j:{12,13,3,5,4,6})b[i++]=p[j]/2048;return b;}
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
     if(b){E.push_back(N);}
     return it->second=j->second;
  }
};
}

namespace twins120{
struct Source{
  vector<LowRecord>L;
  vector<Basis>O;
  vector<Signed>A;

  Restrict R;
  map<pair<int,Basis>,Low>S;
  Source(const char*prefix,const char*file){
    low120::init();
    second120::normalizer=prod(global120::generators[4],global120::generators[4]);
    L=catalog(prefix);O=basefour::orders(5,0);
    ifstream f(file,ios::binary);assert(f);
    int i=0;Signed a;
    while(a.read(f)){
      auto&r=L.at(a.pos-1);auto&p=r.p;
      if(p[3]&&p[4]&&p[5]&&p[6]){
         assert(!p[0]&&!p[1]&&!p[2]);
         A.push_back(a);
      }
      ++i;
    }
    assert(f.eof()&&i==121024&&A.size()==62704);
  }
  Low system(int e,int j){
     auto&a=A.at(j);auto&r=L.at(a.pos-1);
     auto[it,first]=S.try_emplace(make_pair(r.id,R.E[e]));
     if(first)it->second.parity(O.at(r.id),R.E[e]);
     auto u=it->second;u.known(r.p);impose(u,mass(r),a);return u;
  }
  int index(int j,int w){
     auto&a=A.at(j);auto&r=L.at(a.pos-1);
     return R.get(r,a,hm(mass(r)),w);
  }
};
}
namespace twins120{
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
  array<ll,8> audits{};
  void generate(const Low&u){
      int l=label[q];
      for(int k=0;k<8;k++){
         int m=0;
         for(int i=1;i<8;i++)if(sign(i^l,k)>0)m|=1<<i;
         begin(u,m,k?4:8);
      }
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
        ++audits[0];
     }
     if(j==9){
        ++audits[1];
        if(!orbit(false))return;
        auto c=local_row(a.x);
        int n=PS::sval(c[0]);
        if(n>=nmax||PS::sval(c[4])!=n)return;
        ++audits[2];
        auto z=four120::Pair::shrink(c[0],n);
        for(auto v:c)if(!(four120::Pair::shrink(v,n)-z).div(2))return;
        ++audits[3];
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
}
namespace twins120 {
struct Twin{
    Datum r;
    int q,k;
    F t;
    Mat y;
    Twin(const Datum&r,int q,const F&x):r(r),q(q){
       int h=r.mask^(1<<label[q]);k=h?ord2(h):0;
       t=r.t;
       y=local_row(x);
       for(auto&z:y)z=four120::Pair::shrink(z,r.n);
    }
    int ex()const{return r.s==1?0:lowbit(k^label[q]);}
    int wt(int g,int pos)const{
       int s=0;
       for(int i=2;i<6;i++)if(t[i])s+=t[i]*sign(label[i],g)*(i==q||!pos?1:-1);
       return s;
    }
};
vector<Twin> twins(const Traits&t,const Low&u,int q,int j){
    XList B(t,q);
    for(int k=1;k<8;k++)B.begin(u,(1<<label[q])|(1<<k),k==label[q]?1:2);
    vector<Twin>L;
    vector<Datum>shorts;
    for(auto&r:B.rows){
       if(r.t[q]!=4||r.t[j])continue;
       if(r.s==1)shorts.push_back(r);
       else if(r.x[q]*8==t.xt[q])L.emplace_back(r,q,r.x);
    }
    for(auto&r:shorts)for(auto&v:shorts)if(r.x[q]+v.x[q]==t.xt[q]/4)L.emplace_back(r,q,r.x);
    return L;
}
static constexpr int eps(int i){return i<2?i:i+2;}
struct Witness{
   int f[4][7][4]={};
   int g[4][7][4]={};
   void point(int k,int w,const Mat&y,int a){
      auto p=y[a].inv();
      for(int i=1;i<8;i++){
         auto z=y[a^i]*p-Z{U(sign(4,i))};
         auto s=z*z;int j=0;
         for(U v:{z.a,z.b,z.c,z.d})f[k][i-1][j++]+=int(v&31)*w;
         j=0;
         for(U v:{s.a,s.b,s.c,s.d})g[k][i-1][j++]+=int(v&63)*w;
      }
   }
   Witness(const Traits&t,int h){
      for(int r=0;r<4;r++)for(int a=0;a<8;a++)if(sign(h,a)>0){
         int u=16*(eps(r)==a);
         for(int i=2;i<6;i++)u-=sign(label[i],a^eps(r))*t.b[i]/8;
         point(r,u,t.C,a);
      }
   }
   Witness(const Twin&t){
      for(int r=0;r<4;r++)for(int a=0;a<2;a++)point(r,t.wt(eps(r),a),t.y,a*t.ex());
   }
   bool compatible(const Witness&x,const Witness&y)const{
      for(int k=0;k<4;k++)for(int i=0;i<7;i++)for(int j=0;j<4;j++){
         if((f[k][i][j]+x.f[k][i][j]+y.f[k][i][j])%32)return false;
         if((g[k][i][j]+x.g[k][i][j]+y.g[k][i][j])%64)return false;
      }
      return true;
   }
};
}
namespace twins120{
static constexpr int idx[8]={0,2,4,6,1,3,5,7};
static int sig(int h,int n){
   int t=six120::C.masks[h].sig^((n&1)?six120::C.sigpi:0);
   if(t&1)t^=255;
   for(int k=1;k<=7;k++){
      int c=0;for(int i=1;i<8;i++)if(sign(k,i)<0)c|=1<<i;
      if(c==t)return k;
   }
   return 0;
}
static F component(int n,int h){
   auto r=four120::Space::cv(Z{1,1,1,1});
   auto s=residue(half(prod(r,act(h,rho))),64);
   auto t=residue(half(power(residue(act(h,rho),128),4,128)),64);
   return times2(power(t,n/4,64),power(s,n%4,64),64);
}
static int color(F y){
   int v=0;for(int i=0;i<8;i++)v|=(y[i]&1)<<i;return v;
}
struct Unit{
   F z,j;
   int type=0,k=0,n=0,c=0;
   bool leading=false;
   Unit(F z,int n,int mask,F u):z(z),type(mask),k(sig(mask,n)),n(n),leading(leading2(mask,u)){
       j=radical(times2(z,power(rho,n,64),64));
       c=color(times2(z,component(n,0),2));
   }
};
struct Banks{
   Basis W;
   map<pair<int,int>,vector<Unit>> M;
   set<array<int,4>>goal;
   explicit Banks(const Basis&E):W(doubled(E)){
      for(auto&d:get(0,0)){
         array<int,4>q{};
         for(int i=0;i<4;i++)q[i]=rem2(2*d.j[4+i],32);
         assert(d.type==0&&d.leading&&d.c==1);
         goal.insert(q);
      }
   }
   const vector<Unit>&get(int m,int n){
       auto[it,b]=M.try_emplace(make_pair(m,n));auto&V=it->second;
       if(!b)return V;
       auto push=[&](F z){
          z=residue(z,16);
          if(!six120::C.good(z,n,!m))return false;
          auto p=second120::profile(z,n,!m);assert(p);
          V.emplace_back(z,n,p->first,p->second);
          return false;
       };
       if(!m)induction(W).each(push);else{
          auto L=kernel(W,m);for(int j=0;j<n;j++)cut(L);
          Slice(L,n).each(push);
       }
       return V;
   }
   bool possible(const Twin&a){
      if(!a.k)return true;
      int l=label[a.q],n=a.r.n;
      int c=color(four120::Space::cv(a.y[0]));
      int m=n>=4?32:16;
      for(auto&u:get(a.r.mask,n)){
          if(u.c!=c||u.k!=a.k||(l==2&&!u.leading))continue;
          for(auto&g:goal)if(gcd(g[idx[l]-4],m)==gcd(u.j[idx[l]],m))return true;
      }
      return false;
   }
};
using Data=array<int,17>;
struct Certificates{
    set<pair<int,Data>> entries,used;
    Certificates(const char*path){
       ifstream f(path);assert(f);
       for(int i=0;i<15;i++){
          int h;Data a;
          f>>h;for(int&v:a)f>>v;
          for(int k=0;k<16;k++){ll val;f>>val;}
          assert(f&&entries.emplace(h,a).second);
       }
       string line;assert(!(f>>line));
    }
    void require(const Traits&t,const LowRecord&r,int h){
       const auto&p=r.p;
       assert(!p[7]&&p[9]%4096==0&&p[10]%2048==0&&p[11]%2048==0&&p[8]%2048==0);
       Data a{};int n=0;
       a[n++]=16+p[9]/4096;
       for(int j=0;j<6;j++){a[n++]=32-t.b[j];a[n++]=t.b[j];}
       for(int i:{11,9,10,8})a[n++]=p[i]/2048;
       assert(n==17&&entries.count({h,a}));
       used.emplace(h,a);
    }
};
int check(const Traits&t,const Low&u,int j,const LowRecord&r,Banks&K,Certificates&C){
   auto A=twins(t,u,2,j),B=twins(t,u,j,2);
   Witness Z(t,2^label[j]);
   vector<Witness>X,Y;
   for(auto&a:A)X.emplace_back(a);
   for(auto&b:B)Y.emplace_back(b);
   int mask=0;
   for(auto&a:A)for(auto&b:B){
      if(!Z.compatible(X[&a-A.data()],Y[&b-B.data()]))continue;
      if(!K.possible(a)||!K.possible(b))continue;
      assert(label[j]==3);
      if(a.k){
         assert((a.k==1||a.k==6)&&a.k==b.k);
         C.require(t,r,a.k);
         mask|=1<<a.k;
      }else{
         assert(b.k==2&&!t.X[2]);
         assert(abs(a.r.x[2])==32&&abs(b.r.x[2])==32);
         C.require(t,r,2);C.require(t,r,3);
         mask|=1;
      }
   }
   return mask;
}
void run(const char*prefix,const char*file,const char*cert){
 Source A(prefix,file);Certificates C(cert);map<int,Banks>cache;
 array<int,8> counts{},options{},common{},passed{};
 int seen=0,any=0;
 for(int j=0;j<int(A.A.size());j++){
   auto&a=A.A[j];auto&r=A.L.at(a.pos-1);
   for(int i=0;i<14;i++)assert(r.p[i]%2048==0);
   F b=mass(r);
   if(b[2]!=16)continue;
   int k=-1;for(int i=3;i<6;i++)if(b[i]==16){assert(k<0);k=i;}
   assert(k>2&&bmin(b)==3);
   ++counts[label[k]];
   int prev=0;
   for(int w=3;w<=4;w++){
     int e=A.index(j,w);
     if(e<0)break;
     ++options[w];++seen;
     auto u=A.system(e,j);
     Traits t(r,a,w);
     int d=exact(u,60);
     t.tighten(u);
     for(int i=2;i<6;i++)assert(exact(u,1<<i)>=(i==2||i==k?6:5));
     if(exact(u,4|(1<<k))>=7)++common[w];
     auto&K=cache.try_emplace(e,A.R.E[e]).first->second;
     if(!K.goal.empty())prev|=check(t,u,k,r,K,C);
     if(d>=9-w)break;
     assert(w<4);
   }
   if(prev)++any;
   for(int i=0;i<8;i++)if(prev>>i&1)++passed[i];
 }
 assert(C.used==C.entries);
cout<<"Four half pairs "<<counts[3]<<" "<<counts[6]<<" "<<counts[7]<<endl;
cout<<"Denominator "<<options[3]<<" "<<options[4]<<" common "<<common[3]<<" "<<common[4]<<endl;
cout<<"Before real bounds "<<any;
for(int i:{0,1,6})cout<<" "<<passed[i];
cout<<endl;
}
}
#ifndef OCTMULTITWINS_INCLUDE
int main(int argc,char**argv){
    assert(argc==4);
    twins120::run(argv[1],argv[2],argv[3]);
}
#endif
