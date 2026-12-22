// The half-integral pair (2,7), Y120=0. C++17 with assertions.
// Inputs: projection catalog, signed lifts after octmultipairtrace.
// Output: the common list of possible groups, using the identifiers below.
#define OCTMULTIPAIRTRACE_INCLUDE
#include "octmultipairtrace.cc"

namespace pairshapes120 {

using namespace pairtrace120;
using saturate120::Grid;using saturate120::System;
using saturate120::Matrix;using saturate120::matrix;
struct File{
   vector<LowRecord>L;vector<Basis>O;vector<Signed>A;
   Clip c;vector<int>E;
   File(char**v){
      low120::init();second120::normalizer=prod(global120::generators[4],global120::generators[4]);
      L=catalog(v[1]);O=basefour::orders(5,0);
      ifstream src(v[2],ios::binary);Signed a;assert(src);
      while(a.read(src)){
         auto&r=L.at(a.pos-1);if(pairmask(r)!=9||a.xy[11])continue;
         int e=c.tighten(r,a,other_label(9));E.push_back(e);A.push_back(a);
      }
      assert(A.size()==180);
   }
   auto&low(int j){return L.at(A[j].pos-1);}
   auto&basis(int j){return c.E.at(E[j]);}
};


using pairwhole120::masks;using pairwhole120::R;using pairwhole120::M;
using pairwhole120::repr;using four120::Z;using four120::Mat;
// Project the 21-variable lattice onto the seven x and two t entries.
struct Half {
  int i,j,r,t;
  Matrix G;
  System B;
  Half(const Grid&u,const Matrix&g):i(u.i),j(u.j),r(u.k),t(u.l),G(g),B(u.system(g)){}
  bool okx(int k,int w,int x,int y){
      ll a=G[k].xx-w*x*x,b=G[k].uu-w*y*y,c=G[k].xu-w*x*y;
      return a>=0&&b>=0&&a*b>=c*c;
  }
  struct Search{
     int s,m,a,b; Half&Q;
     Tri<21> T{M};
     F x{},lim{};
     Search(Half&Q,int s,int m):s(s),m(m),Q(Q){
        auto L=Q.B;
        for(int k=0;k<7;k++){
           if(!(m>>label[k]&1))for(int t:{0,7,14})L.vanish(k+t);
           lim[k]=isqrt(Q.G[k].xx/s);
        }
        for(auto&r:L.T.A){
           R u{};int h=0;
           for(int k=7;k<21;k++)if(k!=14+Q.r&&k!=14+Q.t)u[h++]=r[k];
           for(int k=0;k<7;k++)u[18-k]=r[k];u[19]=r[14+Q.r];u[20]=r[14+Q.t];T.add(u);
        }
        T.reduce();
     }
     template<class Fn>bool rec(int k,Fn&fn){
        if(k==7){
           auto u=local_row(x);int n=PS::sval(u[0]);
           if(n!=PS::sval(u[4]))return false;
           if(n>10+4*ord2(a+b))return false;
           if(a!=b&&n>10+4*ord2(abs(a-b)))return false;
           // Ratios all one modulo 2.
           for(int g=1;g<8;g++)if(PS::sval(u[0]-u[g])<n+4)return false;
           return fn(x,u,n,m,s,a,b);
        }
        auto&z=T.A[18-k];U w=-32*(a*z[19]+b*z[20]);
        for(int i=0;i<k;i++)w-=x[i]*z[18-i];
        w&=M-1;int d=z[18-k];if(w%d)return false;
        int step=M/d,p=lim[k];
        for(x[k]=-p+rem2(int(w/d)+p,step);x[k]<=p;x[k]+=step){
           if((k==Q.r||k==Q.t)&&!Q.okx(k,s,x[k],32*(k==Q.r?a:b)))continue;
           if(rec(k+1,fn))return true;
        }
        return false;
     }
     template<class Fn>void each(Fn&fn){
       for(a=0;s*a*a<=32;a++)for(b=0;s*b*b<=32;b++){
         if((!a&&!b)||((a+b)&1))continue;
         if(a&&!(m>>Q.i&1))continue;if(b&&!(m>>Q.j&1))continue;
         if((32*(a*T.A[19][19]+b*T.A[19][20])%M)||(32*b*T.A[20][20]%M))continue;
         rec(0,fn);
       }
     }
  };
  template<class Fn>void each(Fn fn){
     masks(i,j,[&](int m,int ss){Search W(*this,ss,m);W.each(fn);});
  }
};

using pairwhole120::signature;
using pairwhole120::bit;
int code_at_three(F,int);
// Projective classes in the fixed lattice E-prime.
struct Class{
   F z;
   int s,mask,lead,gap,gap4,code;
};
struct GL{
 Basis W;map<pair<int,int>,map<int,vector<Class>>>D;
 GL(const Basis&E):W(doubled(E)){}
 auto&get(int m,int n){
  auto[it,first]=D.try_emplace(pair{m,n});auto&V=it->second;if(!first)return V;
  F y0=power(half(power(rho,4,32)),n/4,16);
  auto add=[&](F z){
    z=residue(z,16);if(!six120::C.good(z,n,!m))return false;
    auto p=second120::profile(z,n,!m);assert(p);
    int k=signature(p->first);
    F y=times2(z,y0,16);int gap=16,gap4=16;
    for(int h:{1,2,4}){
       F d=residue(act(h,y)-sign(4,h)*y,16);int a=0;
       if(d!=F{})for(;a<16&&res(d)==0;a++)d=six120::divide(d);else a=16;
       if(h==4)gap4=a;else if(h==2)gap=min(gap,a);
    }
    if(m&&(!pairwhole120::invariant(y)||(!k)||!(m>>k&1)||gap<6||gap4<4))return false;
    if(!m)assert(bit(y)==1&&k==0);
    int lead=leading2(p->first,p->second);
    V[bit(y)].push_back({y,k,p->first,lead,gap,gap4,code_at_three(p->second,p->first)});return false;
  };
  if(m){
      auto r=kernel(W,m);
      for(int j=0;j<n;j++)cut(r);
      if(r.size()==1){if(res(r[0])==1)add(r[0]);}
      else Slice(r,n).each(add);
  }else induction(W).each(add);
  return V;
 }
};

// Six parities, using the even and odd power sums.
int code(const Mat&v,int g){
 int t=0;
 for(int k:{1,2,4}){
   auto y=v[k^g]*v[g].inv()-Z{U(sign(k,4))};assert(y.div(2));
   t=4*t+((y.a+y.c)&2)+(((y.b+y.d)>>1)&1);
 }
 return t;
}
struct Cell{
 int a,b,s,m,n,col,tag;F x;
 Mat C;
 int sig=0,lead=0;
 int c()const{return s*a*a;}
 int d()const{return s*b*b;}
 auto types()const{return F{s,m,n,a,b,col,tag,sig};}
};
struct Rows {
  const LowRecord&r;Signed rec;
  Grid g;Half P;
  vector<Cell>A;
  F x;Mat I;
  Rows(File&f,int j,GL&K):r(f.low(j)),rec(f.A[j]),g(9,r,f.O.at(r.id),f.basis(j)),P(g,matrix(r,rec)){
    x=mirror120::column(r,rec);I=local_row(x);
    for(int h=1;h<8;h++)assert(PS::sval(I[0]-I[h]*U(sign(4,h)))>=8);
    for(int k:{P.r,P.t}){
       System::Row z{};z[7+k]=System::m/32;P.B.T.add(z);
    }
    P.each([&](F x,Mat C,int n,int m,int s,int a,int b){
       if(PS::sval(C[0]-C[2])<n+6||s*a*a>28||s*b*b>28)return false;
       assert(!(n%4)&&n<=12);
       if(a%2&&n>=12)return false;
       auto v=repr(m,a?2:7);
       for(int g:v)if(!b||!a||sign(5,g)>0){
         for(int k=0;k<7;k++)if(x[k]&&sign(label[k]^(a?2:7),g)<0){if(x[k]>0)return false;break;}
       }
       for(auto&c:C)c=c.divide(n/4);
       int col=bit(four120::Space::cv(C[0])),tag=code(C,0);
       for(int k=1;k<8;k++)assert(code(C,k)==tag);
       Cell t{a,b,s,m,n,col,tag,x,C};
       for(auto&v:K.get(m,n)[col]){
          t.sig|=1<<v.s;
          if(v.lead)t.lead|=1<<v.s;
       }
       if(!t.sig)return false;
       assert(s==2||s==4||s==8);
       assert((a==1&&b==1)||(a==2&&b==2)||
              (a==2&&b==0)||(a==0&&b==2));
       if(!tag)assert(col==1||col==11);
       A.push_back(t);return false;
    });
  }
};

// Eight fixed linear combinations modulo 64. There are no carries
// between the four 16-bit lanes in each word, including in products by
// 0..63. We only use necessary congruences, never uniqueness of a hash.
struct Hash{
 using V=uint64_t;
 V x=0,y=0;
 static constexpr V mask=0x003f003f003f003fULL;
 Hash operator+(Hash h)const{return {(x+h.x)&mask,(y+h.y)&mask};}
 Hash operator-(Hash h)const{
    V top=0x0040004000400040ULL;
    return {(x+top-h.x)&mask,(y+top-h.y)&mask};
 }
 Hash operator*(int a)const{return {(x*(a&63))&mask,(y*(a&63))&mask};}
 bool operator<(Hash h)const{return tie(x,y)<tie(h.x,h.y);}
 bool operator==(Hash h)const{return x==h.x&&y==h.y;}
};
// Local character tests for a single position.
struct Moments{
 Hash v;
 static auto gen(){
   array<Hash,8192>D;U seed=24612345;
   for(auto&x:D)for(auto p:{&x.x,&x.y})for(int i=0;i<4;i++){
      seed=seed*1664525u+1013904223u;*p=(*p<<16)|(seed>>26);
   }
   return D;
 }
 int index=0;
 void add(int u){static auto D=gen();assert(index<int(D.size()));if(u&63)v=v+D[index]*u;++index;}
 void add(Z f){for(U x:{f.a,f.b,f.c,f.d})add(x&63);}
 Moments(const Mat&C,int n,int g,int r,int s){
    Z c=C[g].inv();int t[130],k=0,minv=100;
    auto put=[&](Z f){
       assert(f.div(2));add(f);
       for(U z:{f.a,f.b,f.c,f.d}){t[k++]=z&63;minv=min(minv,ord2((z&63)+64));}
    };
    int q[20],l=0;Z z[10];
    for(int i=1;i<8;i++)z[i]=c*C[g^i]-Z{U(sign(i,4))};
    Z u=c*c.bar();
    z[0]=u*U(r*r*(1<<(8-n/2)));
    z[8]=u*U(s*s*(1<<(8-n/2)));
    z[9]=u*U(r*s*(1<<(8-n/2)));
    for(auto a:z)put(a);
    for(auto a:z){
        put((a*a).divide(1));
        for(int h:{int((a.a+a.c)&127),int((a.b+a.d)&127)}){
           q[l++]=h*h/2;add(h*h/2);
        }
    }
    for(int i=0;i<l;i++)t[k++]=q[i]&63;
    if(2*minv<6)for(int i=0;i<k;i++)for(int j=0;j<=i;j++)add(t[i]*t[j]);
 }
};
struct Metric{
   Hash plus,minus,cross;
   void add(const Mat&C,int n,int g,int r,int s){
      auto v=Moments(C,n,g,r,s).v;
      plus=plus+v*(r*r);minus=minus+v*(s*s);cross=cross+v*(r*s);
   }
   Metric(const Cell&c){
      for(int g:repr(c.m,c.a?2:7)){
         int a=c.a*sign(2,g),b=c.b*sign(7,g);
         add(c.C,c.n,g,(a+b)/2,(a-b)/2);
      }
   }
   Metric(const Rows&A){
      for(int g=0;g<8;g++){
         auto n=[&](int i){return (i==g?8:0)-sign(2,i^g)-sign(7,i^g);};
         add(A.I,0,g,n(0),n(1));
      }
   }
};

// Test a common nonzero parity on the entire support.
struct Selected{
 const Rows&R;
 struct Move{
   Metric m;
   Cell y;
 };
 vector<Move>A;
 Metric target;
 F cap{};

 Selected(const Rows&R,int t):R(R),target(R){
    for(auto&a:R.A)if(a.tag==t)A.push_back({Metric(a),a});
    for(int k=0;k<7;k++)cap[k]=R.P.G[k].xx;
 }
 bool rec(int i,int a,int b,int x,int y,int f,Hash p,Hash d,Hash z,F c){
    if(!a&&!b){
       if(x||y||f!=3||!(p==Hash{}&&d==Hash{}&&z==Hash{}))return false;
       return true;
    }
    for(;i<int(A.size());++i){
       auto&u=A[i];auto&q=u.y;
       if(q.c()>a||q.d()>b)continue;
       F v=c;bool ok=true;
       for(int k=0;k<7;k++)if((v[k]-=q.s*q.x[k]*q.x[k])<0){ok=false;break;}
       if(!ok)continue;
       if(rec(i,a-q.c(),b-q.d(),x+q.s*q.a*q.x[2],y+q.s*q.b*q.x[5],f|(q.a&1)|(q.a&&q.lead?2:0),p+u.m.plus,d+u.m.minus,z+u.m.cross,v))return true;
    }
    return false;
 }
 bool test(){return rec(0,32,32,0,0,0,target.plus,target.minus,target.cross,cap);}
};

// Global ratio tests. Use representatives paired by the flip of sqrt(2).
struct Delta {
  Hash weight=Hash{};
  void put(int&a,int u){
     static auto D=Moments::gen();assert(a<int(D.size()));
     weight=weight+D[a++]*(u&63);
  }
  Delta(F z,int g){
     int a=0;
     int t[64]={},n=0;
     auto inv=power(z,95,16);
     auto v=times2(inv,2*::one-times2(inv,z,64),64);
     assert(times2(v,z,64)==::one);
     for(int i=1;i<8;i++){
        F d=residue(act(g,times2(act(i,z),v,64)-sign(i,4)*::one),64);
        for(int j=0;j<8;j++){
           put(a,d[j]*(i>=4&&j<4?2:1)); t[n++]=d[j];
        }
        F s=half(prod(d,d));for(int k:s)put(a,k);
        for(int j:{0,4}){
           int b=d[j]+d[j+2],c=d[j+1]+d[j+3];
           put(a,b*b/2);put(a,c*c/2);
        }
     }
     for(int i=0;i<n;i++)for(int j=i;j<n;j++)put(a,t[i]*t[j]);
  }
};
struct GMetric {
   Hash P,D,X;
   GMetric(F z,int m,int a,int b){
      auto call=[&](int g,int r,int s){
          auto v=Delta(z,g).weight;
          P=P+v*(r*r);D=D+v*(s*s);X=X+v*(r*s);
      };
      if(m){
      auto vs=repr(m,a?2:7);
      if(m==144)vs={0,2};
      if(m==152)vs={0,2,4,6};
      for(int g:vs)assert(find(vs.begin(),vs.end(),g^2)!=vs.end());
      for(int g:vs){
         int u=a*sign(2,g),v=b*sign(7,g);
         call(g,(u+v)/2,(u-v)/2);}
      }
      else for(int g=0;g<8;g++){
         auto n=[&](int i){return (i==g?8:0)-sign(2,i^g)-sign(7,i^g);};
         call(g,n(0),n(1));
      }
   }
   bool operator<(const GMetric&t)const{return tie(P,D,X)<tie(t.P,t.D,t.X);}
};

int code_at_three(F a,int m){
 int t=65536;
 for(int g=0;g<8;g++){
  int n=0;for(int x:six120::normalodd(act(g,a),3))n=3*n+x;
  t=min(t,n);
 }
 return 2*t+(m&1);
}
struct Option {
  int sgn,lead,code,u,v;
  Hash p,d,y;
  auto tiein()const{return tie(p,d,y,sgn,lead,code,u,v);}
  bool operator<(const Option&a)const{return tiein()<a.tiein();}
};
struct Field {
 F tag;
 int s,m,n,a,b,col;
 vector<Option> O;
 vector<int> inds;
 int cost()const{return s*(a?a*a:b*b);}
 int kind()const{return a&&b?2:a?0:b?1:3;}
};
struct Book {
 vector<Field> C;
 vector<int>A[4];
 Book(const Rows&r,GL&K){
   map<F,vector<int>> p; p[F{}]={};
   for(int i=0;i<int(r.A.size());i++)if(!r.A[i].tag)p[r.A[i].types()].push_back(i);
   for(auto&[u,v]:p){
      int s=u[0],m=u[1],n=u[2],a=u[3],b=u[4],col=m?u[5]:1;
      Field f{u,s,m,n,a,b,col,{},v};
      set<Option> options;
      for(auto&z:K.get(m,n)[col]){
         auto q=GMetric(z.z,m,a,b);auto x=radical(z.z);
         int i=lowbit((abs(x[4])*(m?s*a*(1<<n/4):16)&127)|128);
         int j=lowbit((abs(x[7])*(m?s*b*(1<<n/4):16)&127)|128);
         options.insert(Option{z.s,z.lead,z.code,i,j,q.P,q.D,q.X});
      }
      if(!m)for(auto&o:options)assert(o.u==128&&o.v==128&&o.code==162);
      f.O.assign(options.begin(),options.end());
      A[f.kind()].push_back(int(C.size())); C.push_back(f);
   }
 }
};

using Key=pair<Hash,Hash>;
struct Status{
    array<int,8> v{};
    // n4,n8,n4,n8,parity code, leading, J2, J7
    Status operator+(const Status&u)const{
       Status r=*this;
       for(int i=0;i<4;i+=2){
          int a=v[i]+u.v[i];r.v[i]=a>=4?(2+a%2):a;r.v[i+1]^=u.v[i+1];
       }
       r.v[4]^=u.v[4];r.v[5]|=u.v[5];
       for(int i:{6,7}){
          int a=v[i],b=u.v[i];
          if(!a||!b)r.v[i]=a+b;
          else if(a/2==b/2)r.v[i]=a/2*2+((a^b)&1);
          else r.v[i]=min(a,b);
       }
       return r;
    }
    bool good()const{
       for(int i:{0,2})if((v[i]%2)||(!v[i]&&v[i+1]))return false;
       return !v[4]&&v[5]&&!(v[6]%2)&&!(v[7]%2);
    }
    Status()=default;
    Status(const Field&f,const Option&o){
       auto add=[&](int i,int k){
          if(!k)return;
          assert(k==4||k==8); v[i+(k==8)]++;
       };
       if(o.sgn==2)add(0,f.s*f.a);if(o.sgn==7)add(2,f.s*f.b);
       if(f.s==4&&f.a==1){
          assert(o.code==4375||o.code==4428);v[4]=o.code==4375;
       }
       v[5]=f.a&&o.code==162;
       v[6]=o.u<128?o.u*2+1:0;v[7]=o.v<128?o.v*2+1:0;
    }
    bool operator<(const Status&s)const{return v<s.v;}
};
using Ids=vector<int>;
struct Sum {
   Hash p,d,y;Status s;
   auto tiein()const{return tie(p,d,y,s);}
   bool operator<(const Sum&v)const{return tiein()<v.tiein();}
   Sum operator+(const Sum&w)const{return {p+w.p,d+w.d,y+w.y,s+w.s};}
   Key key()const{return {p,d};}
   Key neg()const{return {Hash{}-p,Hash{}-d};}
};
// Mixed groups have a=b. Pure groups have a=0 or b=0.
// Use cost s max(a,b)^2, splitting the mixed list at 16.
struct Pool {
   const Book&B;
   using Set=vector<Sum>;
   vector<Set>D;
   struct Test{
      Ids ids;Set val;
   };
   vector<Test> groups[3][25];
   Pool(const Book&B):B(B){
      for(auto&f:B.C){
         set<Sum>Q;
         for(auto&o:f.O)Q.insert({o.p,o.d,o.y,Status(f,o)});
         D.emplace_back(Q.begin(),Q.end());
      }
      assert(D[0].size()==1&&D[0][0].p==Hash{}&&D[0][0].d==Hash{}&&D[0][0].y==Hash{});
      for(int i=0;i<3;i++){
         Ids list=B.A[i];sort(list.begin(),list.end(),[&](int a,int b){return pair{B.C[a].cost(),a}<pair{B.C[b].cost(),b};});
         Ids z;
         auto add=[&](auto&self,int g,int w,const Set&h)->void{
            if(w%8==0)groups[i][w].push_back({z,h});
            for(int j=g;j<int(list.size());j++){
               int d=list[j];int a=w+B.C[d].cost();
               if(a>(i==2?16:24))continue;
               set<Sum>K;
               for(auto p:h)for(auto q:D[d])K.insert(p+q);
               z.push_back(d);self(self,j,a,Set(K.begin(),K.end()));z.pop_back();
            }
         };
         add(add,0,0,Set{Sum{}});
      }
   }
   using Side=map<Key,vector<pair<Ids,Status>>>;
   Side pure(int w)const{
      Side ret;
      for(auto&x:groups[0][w])for(auto&y:groups[1][w]){
        Ids a=x.ids;a.insert(a.end(),y.ids.begin(),y.ids.end());
        set<pair<Key,Status>>A;
        for(auto&p:x.val)for(auto&q:y.val)if(p.y+q.y==Hash{}){
           auto r=p+q;A.emplace(r.key(),r.s);
        }
        for(auto&[k,s]:A)ret[k].push_back({a,s});
      }
      return ret;
   }
   bool canon(const Ids&v)const{
      for(int i=1;i<int(v.size());i++){
         int a=v[i-1],b=v[i];if(pair{B.C[a].cost(),a}>pair{B.C[b].cost(),b})return false;
      }
      return any_of(v.begin(),v.end(),[&](int i){return B.C[i].a==1;});
   }
   template<class Fn> void run(Fn fn){
      for(int a=8;a<=32;a+=8){
         auto p=pure(32-a);
         set<Ids>C;
         int left=max(a-16,0),right=a-left;
         for(auto&x:groups[2][left])for(auto&y:groups[2][right]){
            Ids v=x.ids;v.insert(v.end(),y.ids.begin(),y.ids.end());if(!canon(v))continue;
            set<Ids>adds;
            for(auto&w:x.val)for(auto&[k,h]:p){
              Key z{Hash{}-k.first-w.p,Hash{}-k.second-w.d};
              auto it=lower_bound(y.val.begin(),y.val.end(),z,
                   [](const Sum&a,const Key&b){return a.key()<b;});
              for(;it!=y.val.end()&&it->key()==z;++it)for(auto&[u,s]:h){
                 if((s+w.s+it->s).good())adds.insert(u);
              }
              if(a==32&&!adds.empty())break;
            }
            for(auto u:adds){u.insert(u.end(),v.begin(),v.end());C.insert(u);}
         }
         for(auto&u:C)fn(a,u);
      }
   }
};

struct XKey {
    Hash p,d,y;
    int u=0,v=0;
    XKey operator+(const XKey&h)const{return {p+h.p,d+h.d,y+h.y,u+h.u,v+h.v};}
    XKey neg()const{return {Hash{}-p,Hash{}-d,Hash{}-y,-u,-v};}
    auto tiein()const{return tie(p,d,y,u,v);}
    bool operator<(const XKey&w)const{return tiein()<w.tiein();}
};
struct Bundle {
   XKey x;
   F cost{};
};
// Restore the seven x entries. At a fixed key only componentwise
// minimal cost vectors need be kept.
struct Matcher {
 const Rows&r;
 map<int,vector<Bundle>> A;
 map<Ids,map<XKey,vector<F>>>cache;
 XKey start;
 F limit;
 static bool leq(const F&a,const F&b){for(int k=0;k<7;k++)if(a[k]>b[k])return false;return true;}
 static void put(vector<F>&V,F f){
   for(auto&v:V)if(leq(v,f))return;
   for(int i=0;i<int(V.size());)if(leq(f,V[i])){V[i]=V.back();V.pop_back();}else i++;
   V.push_back(f);
 }
 static void flat(vector<Bundle>&T,map<XKey,vector<F>>&D){
    for(auto&[k,v]:D)for(auto&f:v)T.push_back({k,f});
 }
 Matcher(const Rows&r,const map<F,int>&m):r(r){
   for(int k=0;k<7;k++)limit[k]=r.P.G[k].xx;
   Metric h(r);start={h.plus,h.minus,h.cross};
   map<int,map<XKey,vector<F>>>v;
   for(auto&a:r.A)if(!a.tag){
      int k=m.at(a.types());
      Metric g(a);XKey x{g.plus,g.minus,g.cross,a.s*a.a*a.x[2],a.s*a.b*a.x[5]};
      F y{};for(int k=0;k<7;k++)y[k]=a.s*a.x[k]*a.x[k];
      put(v[k][x],y);
   }
   for(auto&[k,d]:v)flat(A[k],d);
 }
 const map<XKey,vector<F>>& build(const Ids&u){
    auto[it,fresh]=cache.try_emplace(u);
    auto&T=it->second;if(!fresh)return T;
    if(u.empty()){T[XKey{}].push_back(F{});return T;}
    Ids v=u;v.pop_back();
    for(auto&[h,w]:build(v))for(auto&a:A.at(u.back())){
       XKey k=h+a.x;
       for(auto&f:w){
          auto z=f+a.cost;if(leq(z,limit))put(T[k],z);
       }
    }
    return T;
 }
 bool ok(Ids u){
   ll ca=1,cb=1;Ids v,w;
   for(int d:u)if(!A.count(d))return false;
   sort(u.begin(),u.end(),[&](int i,int j){return A.at(i).size()>A.at(j).size();});
   for(int d:u)if(ca<=cb){ca*=A.at(d).size();v.push_back(d);}else{cb*=A.at(d).size();w.push_back(d);}
   if(ca>cb)swap(v,w);
   const auto&t=build(v);if(t.empty())return false;
   auto rec=[&](auto&self,int i,int k,XKey h,F z)->bool{
      if(i==int(w.size())){
         auto it=t.find(h.neg());if(it==t.end())return false;
         for(auto&f:it->second)if(leq(f+z,limit))return true;
         return false;
      }
      auto&A0=A.at(w[i]);for(int j=k;j<int(A0.size());j++){
        auto&a=A0[j];auto f=z+a.cost;if(!leq(f,limit))continue;
        if(self(self,i+1,i+1<int(w.size())&&w[i+1]==w[i]?j:0,h+a.x,f))return true;
      }
      return false;
   };
   return rec(rec,0,0,start,F{});
 }
};

// These identifiers are the row numbers on the first lattice, excluding
// the induction row. We retain them on the second lattice as well.
int name(const Field&f){
   assert(f.col==1);
   map<F,int> L{
      {{2,20,4,2,0},1}, {{2,20,8,2,0},2},
      {{2,144,4,0,2},5}, {{2,144,8,0,2},6},
      {{4,150,4,0,2},17}, {{4,150,4,1,1},18},
      {{4,150,4,2,0},19}, {{4,150,4,2,2},20},
      {{4,150,8,0,2},21}, {{4,150,8,1,1},23},
      {{4,150,8,2,0},24}, {{4,150,8,2,2},26},
      {{4,150,12,2,2},29},
      {{8,254,4,1,1},39}, {{8,254,8,1,1},40}
   };
   if(f.s<8&&f.a)for(auto&o:f.O)assert(o.code!=162&&!o.lead);
   return L.at({f.s,f.m,f.n,f.a,f.b});
}
void run(char**v){
   File f(v);set<Ids>final;
   assert(f.c.E.size()==2);
   for(int e=0;e<2;e++){
      GL K(f.c.E[e]);int j0=0,n=0;
      while(f.E.at(j0)!=e)++j0;
      int representative=e?120:0;assert(f.E.at(representative)==e);
      Rows first(f,representative,K);
      Book b(first,K);Pool P(b);
      map<F,int> m;
      for(int i=1;i<int(b.C.size());i++)m.emplace(b.C[i].tag,i);
      map<int,vector<Ids>>lists;
      P.run([&](int cost,const Ids&u){lists[cost].push_back(u);});
      for(int j=j0;j<int(f.A.size());j++)if(f.E[j]==e){
         ++n;
         Rows r(f,j,K);set<int> tags;
         for(auto&a:r.A)if(a.tag)tags.insert(a.tag);
         for(int t:tags)assert(!Selected(r,t).test());
         Matcher D(r,m);
         set<Ids> retained;
         for(auto&[k,L]:lists)for(auto&ids:L)if(D.ok(ids)){
            Ids z;for(int i:ids)z.push_back(name(b.C.at(i)));
            retained.insert(z);
         }
         if(final.empty())final=retained;
         assert(retained==final&&retained.size()==63);
      }
      cout<<"Class "<<e<<" "<<n<<" "<<m.size();
      for(int i:{8,16,24,32})cout<<" "<<lists[i].size();
      cout<<endl;
   }
   ofstream out(v[3]);assert(out);
   for(auto&u:final){
      for(int i=0;i<int(u.size());i++)out<<(i?" ":"")<<u[i];
      out<<"\n";
   }
   out.close();assert(out);
   cout<<"Shared lists "<<final.size()<<endl;
}
}
#ifndef OCTMULTIPAIRSHAPES_INCLUDE
int main(int n,char**v){assert(n==4);pairshapes120::run(v);}
#endif
