// At v_2(D)=13/2 in the field of conductor 120. Short effective groups.
// C++17, assertions enabled. Read the same projections as octmultiregular.
#define OCTMULTIREGULAR_INCLUDE
#include "octmultiregular.cc"

namespace short120 {
using namespace reg120;

// Projective data on one group. Exponents refer to rho, not to 2.
struct Item {
    bool valid=false;
    F v{};
    Basis y{};
};
map<pair<int,F>,Item> identified;
F rat[20][8],fac[20];
void setup_short(){
    reg120::setup();
    second120::normalizer=prod(generators[4],generators[4]);
    for(int n=2;n<20;n++){
        fac[n]=power(rho,n,64);
        for(int g=0;g<8;g++)
            rat[n][g]=power(half(prod(act(g,rho),invrho)),n,16);
    }
}
const Item* get(F z,int n){
    z=normal(z,16);
    auto [it,fresh]=identified.try_emplace({n,z});
    Item&x=it->second;
    if(fresh){
        auto p=second120::profile(z,n,false);
        if(p&&((p->first&1)||tr(p->second)%3==0)){
            x.valid=true;
            x.v=times2(fac[n],z,64);
            F inv=power(z,95,16);
            assert(times2(z,inv,16)==::one);
            for(int g=1;g<8;g++)
                x.y[g]=times2(rat[n][g],times2(act(g,z),inv,16),16);
        }
    }
    return x.valid?&x:nullptr;
}

// Sum over the one or two positions on which the active signs agree.
Sums proj(const Item&a,int i,int j,int mask){
    int mate=-1;
    for(int g=1;g<8&&mate<0;g++)if(sign(i^j,g)>0)
        for(int h=1;h<8;h++)if((mask>>h&1)&&sign(h^i,g)<0)mate=g;
    Sums r{};
    for(int g=1;g<8;g++){
       auto b=a.y[g];
       for(int n=0;n<2;n++){
          auto f=mate<0?b:b+act(mate,b);
          r[2*g-2+n]=residue(f,16<<n);if(!n)b=times2(b,b,32);
       }
    }
    return r;
}
// Keep the two J-coordinates together, with a common odd scalar.
Coordinates coords(F x,int i,int j,int c){
  auto a=radical(x);Coordinates y;
  for(int l=0;l<8;l++){
    if(eta[l]==i)y[0]=rem2(a[l]*c,64);
    if(eta[l]==j)y[1]=rem2(a[l]*c,64);
  }
  return y;
}
int canon(int a,int b){
  int k=4096;for(int j=1;j<64;j+=2)k=min(k,64*rem2(a*j,64)+rem2(b*j,64));return k;
}
int canon(Coordinates x){return canon(x[0],x[1]);}
map<pair<int,int>,vector<int>> plus_cache;
const vector<int>& joining(int a,int b){
 if(b<a)swap(a,b);
 auto[it,n]=plus_cache.try_emplace({a,b});if(n){
    set<int> v;for(int g=1;g<64;g+=2)v.insert(canon(a/64+g*(b/64),a%64+g*(b%64)));
    it->second.assign(v.begin(),v.end());
 }
 return it->second;
}
struct Group{
 int m,n;
 bool operator<(const Group&x)const{return tie(m,n)<tie(x.m,x.n);}
 bool operator==(const Group&x)const{return m==x.m&&n==x.n;}
};
using Shape=vector<Group>;
// The first part of a Key identifies the full tuple of ratios and
// squared ratios. The second part represents the two J-coordinates.
// B is the induction target. T and F stand for blocks of 2 and 4.
struct Patterns {
 using Key=pair<int,int>;
 map<Sums,int> lookup;
 vector<Sums> keys;
 map<Key,set<Shape>> B,T,F;
 map<Key,int> added;
 set<Shape> possible;
 int id(Sums a){
    auto[it,fresh]=lookup.try_emplace(a,keys.size());if(fresh)keys.push_back(a);return it->second;
 }
 int merge(int a,int b){
    if(a>b)swap(a,b);
    auto[it,ok]=added.try_emplace({a,b},-1);
    if(ok)it->second=id(combine(keys[a],keys[b]));
    return it->second;
 }
 int minus(int a,int b){
    auto x=keys[a];for(int i=0;i<14;i++)x[i]=residue(x[i]-keys[b][i],16<<(i%2));
    auto it=lookup.find(x);return it==lookup.end()?-1:it->second;
 }
 void add_group(int i,int j,int m,int n,::F z){
    auto p=get(z,n);
    if(!p)return;
    int u=bits(m)==2?1:2;
    assert(n>=6||(n==2&&u==2));
    int y=canon(coords(p->v,i,j,u));
    int x=id(proj(*p,i,j,m));
    (u==1?T:F)[{x,y}].insert({{m,n}});
 }
 Patterns(int pair,Basis E){
    int i=pair/10,j=pair%10;
    for(auto&v:E)v=2*v;
    for(auto p:units(E,255)){
       int k=canon(coords(p->val,i,j,4));
       B[{id(sums(*p,i,j,255)),k}];
    }
    for(auto s:supports())if(s.d<7&&(s.mask>>i&1)&&(s.mask>>j&1)){
        auto R=kernel(E,s.mask);
        for(int n=0;n<20;n++){
            if(n>=2){
                Slice A(R,n);
                A.each([&](::F z){add_group(i,j,s.mask,n,z);return false;});
            }
            cut(R);
        }
    }
    // Combine two short groups and allow all relative odd scalars.
    for(auto&[a,x]:T)for(auto&[b,y]:T)if(a<=b){
      int k=merge(a.first,b.first);
      for(auto j:joining(a.second,b.second)){
         auto&z=F[{k,j}];
         for(auto&v:x)for(auto&w:y){
            Shape g=v;g.push_back(w.front());sort(g.begin(),g.end());z.insert(g);
         }
      }
    }
    for(auto&[b,w]:B)for(auto&[a,x]:F){
       int h=minus(b.first,a.first);if(h<0)continue;
       for(auto c:joining(a.second,b.second)){
          Key k{h,c};if(k<a)continue;
          auto p=F.find(k);if(p==F.end())continue;
          for(auto&t:x)for(auto&u:p->second){
             Shape z=t;z.insert(z.end(),u.begin(),u.end());sort(z.begin(),z.end());possible.insert(z);
          }
       }
    }
 }
};

struct Boxes {
    map<pair<int,Basis>,set<Shape>> data;
    const set<Shape>& get(const LowRecord&r){
        int p=modes(r);
        auto [it,f]=data.try_emplace({p,r.E});
        if(f){
            Patterns P(p,r.E);
            it->second=move(P.possible);
            for(auto&s:it->second){
                assert(!s.empty());
                for(auto g:s)assert((g.n==2)==(s[0].n==2));
            }
        }
        return it->second;
    }
};

// Row projection. The even conductors in x,z are in the order
// 12,60,8,40,24,120, followed by 5. i and k are positions here.
using four120::PS;using four120::root;
using Tuple=array<int,7>;
using Rows=vector<Tuple>;
using Equation=RowU<21>;
constexpr int M=1<<18,q=32;
constexpr int i=2; int k;

// Put u_i,u_k last so they are assigned first.
// The first 12 places contain the other five u's and the seven z's.
int u(int j){return j==i?20:j==k?19:j==6?4:j<2?j:j-1-(j>k);}
int delta(int j){return j==2||j==3?1:-1;}
Tri<21> common(const Basis& W){
    static const auto maps=lens::highmaps();
    Tri<21> G(M);
    for(int t=0;t<5;t++)for(auto a:D0){
        Equation r{};
        for(int j=0;j<7;j++){
            U x=a[j]*(M/8);
            if(t==0)r[12+j]+=x;
            if(t==1)r[5+j]+=x;
            if(t==2&&j<2)r[u(j)]+=x;
            if(t>=3&&2<=j&&j<6)r[u(j)]+=t==4?-delta(j)*x:x;
        }
        G.add(r);
    }
    // The translated rotation congruences through 32.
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
                Equation r{};
                for(int j=0;j<7;j++){
                    r[12+j]=(t?-f:f)*A[t][h][j];
                    if(t)r[5+j]=(t==1||(a&1)?f:-f)*A[t-1][h][j];
                    if(t>=2&&!(a&1)&&j==6)
                        r[u(j)]=2*f*A[t-2][h][j]*(t==2||(a&2)?1:-1);
                    if(t>=2&&(a&1)&&j<2)
                        r[u(j)]=2*f*A[t-2][h][j]*(t==2||(a&2)?1:-1);
                    if(t>=3&&(a&1)&&2<=j&&j<6)
                        r[u(j)]=4*f*A[t-3][h][j]*(t==3||(a&4)?1:-1)*
                                ((a&2)?-delta(j):1);
                }
                G.add(r);
            }
        }
    }
    G.reduce();
    return G;
}
struct SearchRows{
 const LowRecord&r;
 Tri<21>G;
 Tuple x{},limit{};
 int x2,y2;
 vector<array<int,10>> rows;
 SearchRows(const LowRecord&r,const Tri<21>&B):r(r),G(B){
    auto a=r.p;for(auto&v:a)v/=D/32;
    x2=a[10];y2=a[11];
    auto force=[&](int l,int h=-1,int b=0){
        Equation r{};r[l]=1;if(h>=0)r[h]=b;G.add(r);
    };
    static const auto maps=lens::highmaps();
    for(auto z:r.E)for(int g=0;g<8;g++)for(int l=0;l<2;l++){
       Equation e{};F y=act(g,z);
       for(int j=0;j<8;j++)for(int h=0;h<7;h++)e[12+h]+=U(y[j])*maps[l][j][h]*(M/(8*q));
       G.add(e);
    }
    for(int j=0;j<6;j++){
       int b=a[array<int,6>{12,13,3,5,4,6}[j]],m=q-b;
       int X=(j==2?x2:0),Y=(j==2?y2:0);
       limit[j]=8*(q*m-X*X);
       if(m&&abs(X)==m)force(u(j),12+j,-4*signum(X));
       if(b&&abs(Y)==b)force(u(j),5+j,2*signum(Y));
       if(!m||!b)force(u(j));
       if(q*b==Y*Y)force(5+j);
    }
    int t=(32-a[7]+a[9])/2;
    limit[6]=4*q*(t+a[8])-8*a[8]*a[8];
    if(!a[7])force(u(6));if(a[9]==q)force(11);
    for(int j=0;j<7;j++)if(!limit[j])force(12+j);
    G.reduce();
    for(int j=19;j<=20;j++)if((64*(G.A[j][19]+G.A[j][20]))%(unsigned)M)return;
    rec(6,(1<<i)|(1<<k));
 }
 void push(int mask){
    Z y[2]{};
    for(int g=0;g<2;g++)for(int l=0;l<4;l++){
       int a=0;for(int j=0;j<7;j++)a+=x[j]*D0[l+4*g][j];
       assert(a%8==0);y[g]=y[g]+root[l]*U(a/8);
    }
    int n=PS::sval(y[0]);
    if(n<2||n>=20||n!=PS::sval(y[1]))return;
    int b=0;for(int j=0;j<7;j++)if(mask>>j&1)b|=1<<label[j];
    int s=PS::size(mask);
    array<int,10> a{s,n,b};copy(x.begin(),x.end(),a.begin()+3);
    rows.push_back(a);
 }
 void rec(int j,int mask){
    if(j<0){push(mask);return;}
    const auto&r=G.A[12+j];
    U y=-64*(r[19]+r[20]);
    for(int h=j+1;h<7;h++)y-=r[12+h]*x[h];
    U d=r[12+j];if(y&(d-1))return;
    int step=M/d,z=(y&(M-1))/d;
    if(!z){x[j]=0;rec(j-1,mask);}
    int m=mask|(1<<j),w=PS::size(m);
    if(w>4)return;
    for(int h=j+1;h<7;h++)if(w*x[h]*x[h]>limit[h])return;
    int hi=isqrt(limit[j]/w),lo=PS::size(mask)<w?1:-hi;
    for(int t=lo+rem2(z-lo,step);t<=hi;t+=step)if(t){
        x[j]=t;rec(j-1,m);
    }
 }
};
// C rows on scale 128. Before taking ratios remove a common
// factor 2^(n/4) (integer division) and (1-zeta_8)^(n mod 4).
using four120::Z;using four120::Mat;
Mat rowC(Tuple x,bool vacuum=false){
    Mat y{};
    for(int g=0;g<8;g+=4){
      for(int l=0;l<4;l++){
         int v=vacuum?32*D0[g+l][7]:0;
         for(int j=0;j<7;j++)v+=D0[g+l][j]*x[j];
         assert(v%8==0);y[g]=y[g]+root[l]*U(v/8);
      }
      for(int h=1;h<4;h++)y[g+h]=y[g].shift(h);
    }
    return y;
}
Mat strip(Mat x,int n){
    for(auto&t:x){
       t=t.divide(n/4);
       for(int l=0;l<n%4;l++)t=(t*Z{1,1,1,1}).divide(1);
    }
    return x;
}
struct Dist {
    // H in G, and one coset representative outside it.
    int pair,DH;
    array<int,4> H={};
    int shift;
    explicit Dist(int pair):pair(pair){
       DH=2^(pair%10);int t=0;shift=0;
       for(int g=0;g<8;g++)if(sign(DH,g)<0){if(!shift)shift=g;}else H[t++]=g;
       assert(t==4);
    }
};
// In each of the two translates use 2f,f^2 modulo 32 for h=1..7.
using Vec=array<Z,28>;
Vec value(const Mat&x,int g,int trans){
   Vec a{};int n=0;
   for(int h:{g,g^trans}){
      Z y=x[h].inv();
      for(int k=1;k<8;k++){
         Z v=x[h^k]*y;
         a[n++]=v*2;a[n++]=v*v;
      }
   }
   return a;
}
Vec plusv(Vec a,const Vec&b,int m=1){
   for(int i=0;i<28;i++)a[i]=a[i]+b[i]*U(m);
   return a;
}
uint64_t key(const Vec&v){
   uint64_t w=0;
   for(auto z:v)w=1009*w+(z.a&31)+((z.b&31)<<5)+((z.c&31)<<10)+((z.d&31)<<15);
   return w;
}
bool same(const Vec&a,const Vec&b){
   for(int h=0;h<28;h++)if(!(a[h]-b[h]).div(32))return false;
   return true;
}
struct Target{
   Vec T,L;
   uint64_t t,l;
   Target(const Dist&d,Mat C){
       C=strip(C,2);
       Vec v=value(C,0,d.shift),y{};
       for(int g:d.H)y=plusv(y,value(C,g,d.shift));
       T=plusv(y,v,-8);L=plusv(y,v,-4);
       t=key(T);l=key(L);
   }
};
// Replay the five unknown X coordinates of each projection. Count
// only these lifts, without expanding the last five Y coordinates.
struct SignedX {
  virtual void test(const LowRecord&r,const Dist&d,Tuple x)=0;
  virtual void start(const LowRecord&r,const Dist&d,const Basis&b){}
  virtual void end(const LowRecord&r,const Dist&d){}
  virtual ~SignedX()=default;
  void group(const Basis&b,vector<LowRecord> records){
    int id=records.front().id;
    Odd L(5,2,b);assert(L.ok(L.H));
    Gram G(32,b,basefour::equations(32,2,b));
    Vac V(32,b,G,3,1<<23);lens::last(V,b,5,true);
    Bounds32 cost;Counts cnt{};Visitor h;
    low120::Search s(2,id,b,V,L,cost,cnt,h,false);
    for(auto&r:records){
       Dist d(modes(r));
       k=probe::inv[d.pair%10];
       for(int l=1;l<18;l++)s.a[s.o[l]]=r.p[l-1];
       assert(s.good());
       auto u=s.lift();
       Stable S(u,2,V);
       auto R=s.center.ring(S,s.m,2);
       int matches=0;
       start(r,d,b);
       ll nx=0;
       for(auto&x:s.expand(R))if(x.E==r.E){
           ++matches;
           for(int l=0;l<18;l++)
               assert(x.initial(s.a,l)==rem2(s.a[s.o[l]],x.step(l)));
           auto rec=[&](auto&& rec,int t)->void{
             if(t==23){
                auto a=s.lift();Tuple w{};
                for(int l=0;l<7;l++){int v=a[off+X12+l];assert(v%(D/32)==0);w[l]=v/(D/32);}
                if(!nx){
                   Stable H(a,2,V);auto c=rowC(w,true);
                   for(int g=0;g<8;g++)assert((H.P[0].p[g].divide(11)-c[g]).div(1<<20));
                }
                ++nx;test(r,d,w);return;
             }
             int p=s.o[t],i=p-probe::X(0);
             int h=D-s.a[probe::A(i)]-s.a[probe::B(i)],l=-h;
             int d=x.step(t),m=x.initial(s.a,t);
             if(m==MM)return;
             for(int v=l+rem2(m-l,d);v<=h;v+=d){
                 s.a[p]=v;rec(rec,t+1);
             }
             s.a[p]=0;
           };
           rec(rec,18);
       }
       assert(matches==1&&nx==r.nx);
       end(r,d);
    }
  }
  void run(istream&in){
    auto O=basefour::orders(5,2);assert(O.size()==7418);
    map<int,vector<LowRecord>> rows;
    LowRecord r;int n=0;
    while(r.read(in)){
       ++n;
       if(modes(r)&&modes(r)!=36)rows[r.id].push_back(r);
    }
    assert(n==14151&&in.eof());
    for(auto&[id,R]:rows)group(O.at(id),R);
  }
};
// One projected C row and its mate on the same half of the support.
struct XI{
    Tuple x{};int m,n,s;Mat a;Vec f,w;
    XI(const Dist&d,const array<int,10>&row):m(row[2]),n(row[1]),s(row[0]){
       copy(row.begin()+3,row.end(),x.begin());
       a=strip(rowC(x),n);
       int mate=0;
       if(s==4)for(auto h:d.H)if(!mate)
          for(int l=1;l<8;l++)if((m>>l&1)&&sign(l^2,h)<0)mate=h;
       assert((mate>0)==(s==4));f=value(a,0,d.shift);w=value(a,mate,d.shift);
    }
};
bool negsum(const Vec&a,const Vec&b,const Vec&t){
   for(int j=0;j<28;j++)if(!(a[j]+b[j]+t[j]).div(32))return false;
   return true;
}
using Weights=array<int,4>;
vector<Weights> weights(){
   vector<Weights> out;
   for(int i=-3;i<=3;i++)for(int j=-3;j<=3;j++)for(int k=-3;k<=3;k++){
       int l=-i-j-k;if(i*i+j*j+k*k+l*l<=12)out.push_back({i,j,k,l});
   }
   return out;
}
bool testw(const array<const Vec*,4>&v,const Weights&w,const Vec&L){
   for(int j=0;j<28;j++){
      Z a=L[j];
      for(int l=0;l<4;l++)a=a-(*v[l])[j]*U(w[l]);
      if(!a.div(32))return false;
   }
   return true;
}
bool any4(const array<const Vec*,4>&a,const Vec&L,bool paired){
   static const auto W=weights();
   for(auto w:W)if((!paired||w[2]==w[3])&&testw(a,w,L))return true;
   return false;
}

// An Agg contributes two positions, from one group of four
// or two groups of two. Store also the seven sums of squares.
struct Agg {
  int a,b;
  Tuple norm{};
  int u,v;
  Vec z;
};
struct Pool {
    const Dist& d;
    const SearchRows& A;
    vector<XI> X;map<Group,vector<int>> groups;
    map<Shape,vector<Agg>> pools;
    Pool(const Dist&d,const SearchRows&r):d(d),A(r){
       for(auto&x:r.rows)X.emplace_back(d,x);
    }
    vector<int>& indices(Group g){
       auto[it,fresh]=groups.try_emplace(g);
       auto&v=it->second;
       if(fresh)for(int j=0;j<int(X.size());j++){
           auto&x=X[j];
           if(x.n==g.n&&(x.m&g.m)==x.m)v.push_back(j);
       }
       return v;
    }
    vector<Agg>&bucket(Shape s){
       auto[it,fresh]=pools.try_emplace(s);
       auto&v=it->second;
       if(!fresh)return v;
       auto add=[&](int a,int b,bool equal){
          auto&x=X[a];auto&y=X[b];
          Tuple l{};
          for(int h=0;h<7;h++){
              l[h]=2*(x.x[h]*x.x[h]+y.x[h]*y.x[h]);
              if(l[h]>A.limit[h])return;
          }
          v.push_back({a,b,l,x.x[i]+y.x[i],x.x[k]+y.x[k],plusv(x.f,equal?x.w:y.f)});
       };
       if(s.size()==1){
          for(int a:indices(s[0]))add(a,a,true);
       }else{
          assert(s.size()==2);
          for(int a:indices(s[0]))for(int b:indices(s[1]))if(a<=b||!(s[0]==s[1]))add(a,b,false);
       }
       return v;
    }
};
// On induction, T is minus the required unweighted sum, L the
// required weighted sum. Use simultaneous stabilizers first.
struct Task{
    Dist d;Target y;
    int fixed=0;
    set<int> yk;
    Task(const Dist&d,Tuple x):d(d),y(d,rowC(x,true)){
      for(int h:d.H)if(h){
         int b=2*(h-1);
         for(auto n:{b,b+1,b+14,b+15})if(!y.L[n].div(32)||!(y.T[n]+root[0]*U(n%2?4:8*sign(2,h))).div(32))fixed|=1<<h;
      }
      yk.insert(x[k]);
    }
    int skip(const Shape&s){
       int b=255;
       for(auto&t:s){
          int c=0;
          for(int h:d.H)if(h){
             bool ok=true;
             for(int l=1;l<8;l++)if((t.m>>l&1)&&sign(l^2,h)<0)ok=false;
             if(ok)c|=1<<h;
          }
          b&=c;
       }
       if(b&fixed)return 2;
       return 0;
    }
};
struct Solve{
  int best[5][2]{};
  set<Shape> pass;
  Solve(Pool&P,const set<Shape>&shapes,Task&t){
    for(auto s:shapes){
      int c=s.size(),q=0;
      for(auto&g:s)q|=g.n!=2;
      auto& B=best[c][q];B=max(B,1);
      if(t.skip(s))continue;
      B=max(B,2);
      Shape a,b;
      for(auto g:s)(bits(g.m)==2?a:b).push_back(g);
      if(!a.empty()){
         assert(a.size()==2||a.size()==4);
         if(a.size()==4){b={a[2],a[3]};a.resize(2);}
      }else{assert(b.size()==2);a={b.back()};b.pop_back();}
      auto&v=P.bucket(a);if(v.empty())continue;
      auto&w=P.bucket(b);if(w.empty())continue;
      B=max(B,3);
      for(auto&x:v)for(auto&y:w){
          if(x.u+y.u!=4*P.A.x2||(x.v+y.v)%4||!t.yk.count((x.v+y.v)/4))continue;
          bool ok=true;
          for(int g=0;g<7;g++){
             int n=P.A.limit[g]-x.norm[g]-y.norm[g];
             if(n<0||(g==k&&n<(x.v+y.v)*(x.v+y.v)/2)){ok=false;break;}
          }
          if(!ok)continue;
          B=max(B,4);
          if(!negsum(x.z,y.z,t.y.T))continue;
          B=max(B,5);
          auto &z=P.X;
          array<const Vec*,4> U={
             &z[x.a].f,a.size()==1?&z[x.b].w:&z[x.b].f,
             &z[y.a].f,b.size()==1?&z[y.b].w:&z[y.b].f};
          // When one group is fixed pointwise and a second pair
          // exchanged, the two weights on that pair must agree.
          bool different=(c==2&&a[0].m!=b[0].m);
          if(!any4(U,t.y.L,c==3||different))continue;
          if(different&&!any4({U[2],U[3],U[0],U[1]},t.y.L,true))continue;
          B=max(B,6);
          pass.insert(s);
          goto end;
      }
      end:;
    }
  }
};

struct Survey:SignedX{
   map<pair<uint64_t,uint64_t>,Task> tests;
   Boxes R;
   Tri<21> T{M};
   int last=-1,lastp=-1;
   map<int,array<ll,11>> totals;
   void test(const LowRecord&r,const Dist&d,Tuple x)override{
      Task a(d,x);
      auto [it,b]=tests.try_emplace({a.y.t,a.y.l},a);
      if(!b){
         auto&p=it->second;
         // Check all the coordinates when a hash is repeated.
         assert(same(p.y.T,a.y.T)&&same(p.y.L,a.y.L));
         p.yk.insert(x[k]);
      }
   }
   void end(const LowRecord&r,const Dist&d)override{
      const auto&s=R.get(r);
      auto&u=totals[d.pair];
      u[0]++;u[1]+=r.nx;u[2]+=tests.size();
      if(s.empty()){tests.clear();return;}
      SearchRows A(r,T);
      Pool P(d,A);
      int stage=0,mask=0;
      for(auto&[key,x]:tests){
          Solve q(P,s,x);
          for(int i=2;i<=4;i++)stage=max(stage,q.best[i][1]);
          for(auto&v:q.pass){
             assert(v.size()==2&&v[0].n==2&&v[1]==v[0]);
             int m=v[0].m;
             assert((d.pair==23&&m==60)||
                    (d.pair==26&&(m==84||m==102))||
                    (d.pair==27&&(m==150||m==164)));
             mask=m;
          }
      }
      for(int i=1;i<=6;i++)if(stage>=i)u[2+i]++;
      if(mask){u[9]++;u[10]+=r.ny;}
      tests.clear();
   }
   void start(const LowRecord&r,const Dist&d,const Basis&b)override{
      if(last!=r.id||lastp!=d.pair){
         T=common(b);last=r.id;lastp=d.pair;
      }
   }
   void print(){
      cout<<"Pair and lattice tests "<<R.data.size()<<endl;
      for(auto&[p,v]:totals){
         cout<<"Pair "<<p;
         for(auto x:v)cout<<" "<<x;
         cout<<endl;
      }
   }
};
}
#ifndef OCTMULTISHORTGROUPS_INCLUDE
int main(int n,char**c){
    assert(n==2);
    low120::init();
    short120::setup_short();
    ifstream file(c[1]);assert(file);
    short120::Survey S;
    S.run(file);
    S.print();
}
#endif
