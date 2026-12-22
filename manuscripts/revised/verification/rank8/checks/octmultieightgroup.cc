// Regular orbits with nonunit dimension, dyadic valuation 13/2.
// C++17 with assertions. Supply the j=2 file of 14151 projections.
#define OCTMULTISHORTGROUPS_INCLUDE
#include "octmultishortgroups.cc"
#include <climits>

namespace short120 {
// Enumerate a C row with eight physical translates, fixing the two
// entries of U at the representative. k is the position of mode j.
struct Row8{
  Tuple x;
  int n;
  Mat a;
  int mask;
  Row8(Tuple x,int n,Mat a,int mask):x(x),n(n),a(a),mask(mask){}
};
struct Search8:SearchRows{
  vector<Row8> adj;
  Search8(const LowRecord&r,const Tri<21>&W):SearchRows(r,W){
    for(int j=19;j<=20;j++)if((64*(G.A[j][19]+G.A[j][20]))%(unsigned)M)return;
    pick(6,(1<<i)|(1<<k));
  }
  void pick(int j,int m){
    if(j<0){
       auto a=rowC(x);
       int n=PS::sval(a[0]);
       if(n!=PS::sval(a[4])||n<2||n>=20)return;
       adj.emplace_back(x,n,strip(a,n),m);
       return;
    }
    const auto&r=G.A[12+j];
    U y=-64*(r[19]+r[20]);
    for(int h=j+1;h<7;h++)y-=r[12+h]*x[h];
    U d=r[12+j];if(y&(d-1))return;
    int step=M/d,z=(y&(M-1))/d;
    if(!z&&(j!=i||x2==0)){x[j]=0;pick(j-1,m);}
    int b=m|(1<<j),w=PS::size(b);
    // On the second active mode X=x/q, so 8x^2<=8(q^2 a-x^2).
    int hi=isqrt(limit[j]/(j==k?16:8)),lo=PS::size(m)<w?1:-hi;
    if(j==i){lo=max(lo,x2);hi=min(hi,x2);}
    for(int t=lo+rem2(z-lo,step);t<=hi;t+=step)if(t){
        x[j]=t;pick(j-1,b);
    }
  }
};
struct Match8 {
  int n,mask;
  Tuple x;
  vector<Weights> w;
  Match8(int n,int mask,Tuple x):n(n),mask(mask),x(x){}
};
struct Xtest {
  const Task&t;vector<Match8> found;
  explicit Xtest(const Task&t):t(t){}
  void accept(const Row8&r){
    if(!t.yk.count(r.x[k]))return;
    array<Vec,4> v{};
    Vec sum=t.y.T;
    for(int b=0;b<4;b++){
        v[b]=value(r.a,t.d.H[b],t.d.shift);
        sum=plusv(sum,v[b]);
    }
    for(auto z:sum)if(!z.div(32))return;
    static const auto W=weights();
    Match8 m(r.n,r.mask,r.x);
    // Enforce the weighted congruence at each translate in H.
    for(auto&w:W){
       bool ok=true;
       for(int b=0;b<4;b++){
          array<const Vec*,4> a{&v[b],&v[b^1],&v[b^2],&v[b^3]};
          if(!testw(a,w,t.y.L)){ok=false;break;}
       }
       if(ok)m.w.push_back(w);
    }
    if(!m.w.empty())found.push_back(m);
  }
};
using Groups=map<int,vector<LowRecord>>;
struct Pre:SignedX{
  int flag;
  Groups selected;
  map<int,array<ll,4>> count;
  explicit Pre(int f):flag(f){assert(f==1||f==2);}
  map<pair<uint64_t,uint64_t>,Task> tests;
  int last=-1,lastp=-1;Tri<21> T{M};
  void start(const LowRecord&r,const Dist&d,const Basis&b)override{
      if(last!=r.id||lastp!=d.pair){
          T=common(b);last=r.id;lastp=d.pair;
      }
  }
  void test(const LowRecord&r,const Dist&d,Tuple x)override{
      Task a(d,x);
      auto [it,b]=tests.try_emplace({a.y.t,a.y.l},a);
      if(!b){auto&p=it->second;assert(same(p.y.T,a.y.T)&&same(p.y.L,a.y.L));p.yk.insert(x[k]);}
  }
  void end(const LowRecord&r,const Dist&d)override{
      Search8 A(r,T);
      auto& z=count[d.pair];
      ++z[0];z[1]+=r.ny;
      for(auto&[key,t]:tests){
         Xtest h(t);
         for(auto&x:A.adj)if((x.n==2?1:2)==flag){
            h.accept(x);if(!h.found.empty())break;
         }
         if(!h.found.empty()){
            selected[r.id].push_back(r);
            ++z[2];z[3]+=r.ny;
            break;
         }
      }
      tests.clear();
  }
  void collect(istream&in,const vector<Basis>&O){
      ifstream f("octmultiregular.txt");assert(f);
      Reduction B(f);Groups starts;
      LowRecord r;int n=0;
      while(r.read(in)){
         ++n;
         int p=modes(r);if(!p||p==36)continue;
         for(auto t:B.apply(r))if(t.type==(flag==2?0:8)){
            starts[r.id].push_back(r);break;
         }
      }
      assert(n==14151&&in.eof());
      for(auto&[id,R]:starts)group(O.at(id),R);
      for(auto&[p,z]:count){
         cout<<"Pair "<<p;
         for(auto x:z)cout<<" "<<x;
         cout<<endl;
      }
  }
};

// For each w try all y on the other coset. eig lists the
// eigenvalues on the seven nonconstant Fourier vectors.
struct Spect {
   Tuple eig;
   Weights w,y;
};
using Array=vector<Spect>;
struct Spectra{
 const Dist&d;
 map<Weights,Array> data;
 Spectra(const Dist&d):d(d){}
 const Array& get(Weights w){
    auto[it,f]=data.try_emplace(w);
    if(!f)return it->second;
    static auto Y=weights();
    for(auto&y:Y){
       int q=0;
       for(int i=0;i<4;i++)q+=w[i]*w[i]+y[i]*y[i];
       if(q>12)continue;
       bool yes=true;Tuple u{};
       for(int l=0;l<7;l++){
          int t=label[l]^2;
          for(int i=0;i<4;i++)u[l]+=(w[i]+sign(t,d.shift)*y[i])*sign(t,d.H[i]);
          if(abs(u[l])>4)yes=false;
       }
       if(yes)it->second.push_back({u,w,y});
    }
    return it->second;
 }
};
bool across(const Row8&r,const Dist&d,const Weights&w){
    {
        Vec a{};
        for(int g=0;g<4;g++)if(w[g]){
            auto b=value(r.a,d.H[g],d.shift);
            a=plusv(a,b,w[g]);
        }
        for(auto &z:a)if(!z.div(32))return false;
    }
    return true;
}
// Restored coordinates on scale 32.
struct Signed {
 Tuple X{},Y{},a{},b{};
 int t,r,v;
 Signed(const Spec&W){
   auto get=[&](int l){int x=W[off+l];assert(x%(D/32)==0);return x/(D/32);};
   for(int l=0;l<7;l++){
      X[l]=get(X12+l);Y[l]=get(Y12+l);
      if(l<6){a[l]=get(A12+2*l);b[l]=get(A12+2*l+1);assert(a[l]+b[l]==32);}
   }
   t=get(T);r=get(X5);v=get(Y5);
 }
 bool angular(Tuple c,Tuple f){
   for(int l=0;l<7;l++)if(l!=i&&l!=k){
      int t0=l==6?16*(t+r)-r*r:32*a[l]-X[l]*X[l];
      int n=8*c[l]*c[l];if(n>(4+f[l])*t0)return false;
   }
   return true;
 }
 bool stable(const Assignment&s,const Row8&z){
    auto a=rowC(z.x);
    for(int g=0;g<8;g++)a[g]=a[g].strip(2)*s.S.q0[g];
    return s.M.test(a)&&!s.S.apply(a,true);
 }
};
// Keep the feasible C rows together with their allowed spectra.
struct Check {
 const Assignment&s;
 Search8&A;
 const Dist&d;
 Signed h;
 Spectra&v;
 int ntype;
 int cnt[10]{};
 struct Remaining{
    int n;Tuple x;
    vector<Spect> R;
 };
 vector<Remaining> survivors;
 Check(const Assignment&s,Search8&A,const Dist&d,Spectra&v,int nt):s(s),A(A),d(d),h(s.u),v(v),ntype(nt){
    Task t(d,h.X);
    for(auto&z:A.adj){
        if(z.x[k]!=h.X[k]||((z.n==2)?!(nt&1):!(nt&2)))continue;
        cnt[0]++;
        Xtest T(t);T.accept(z);if(T.found.empty())continue;
        cnt[1]++;
        if(!h.stable(s,z))continue;
        cnt[2]++;
        vector<Spect> R;
        for(auto w:T.found[0].w){
            if(z.n>2&&w[0]==3)continue;
            for(auto&L:v.get(w))if(h.angular(z.x,L.eig))R.push_back(L);
        }
        if(R.empty())continue;
        cnt[3]++;
        vector<Spect>B;
        map<Weights,bool> cache;
        for(auto&L:R){
           auto [it,fresh]=cache.try_emplace(L.y);
           if(fresh)it->second=across(z,d,L.y);
           if(it->second)B.push_back(L);
        }
        if(B.empty())continue;
        cnt[4]++;
        survivors.push_back({z.n,z.x,move(B)});
    }
 }
};
struct Replay:Visitor{
    const vector<LowRecord>* ptr=nullptr;
    int index=0,last=-1,lastp=-1,nt;
    Tri<21> H{M};
    unique_ptr<Search8> A;
    unique_ptr<Dist> d;
    unique_ptr<Spectra> v;
    ll totals[8]{};
    bool prefix(const Prefix&P)override{
       auto&r=ptr->at(index++);assert(P.id==r.id&&P.E==r.E);
       int p=modes(r);k=probe::inv[p%10];
       if(last!=r.id||lastp!=p){
           H=common(P.b);last=r.id;lastp=p;
           d=make_unique<Dist>(p);v=make_unique<Spectra>(*d);
       }
       A=make_unique<Search8>(r,H);
       return true;
    }
    void visit(const Assignment&s)override{
        Check C(s,*A,*d,*v,nt);
        totals[0]++;for(int j=0;j<5;j++)totals[j+1]+=C.cnt[j]>0;
        totals[6]+=C.cnt[4];
        for(auto&R:C.survivors){
            totals[7]+=R.R.size();
            report(s,C,R);
        }
    }
    virtual void report(const Assignment&s,Check&C,const Check::Remaining&R)=0;
    void run(Pre&pre,const vector<Basis>&O){
       nt=pre.flag;Counts c{};Bounds32 cost;
       for(auto&[id,R]:pre.selected){
           ptr=&R;index=0;
           low120::replay(2,O.at(id),R,cost,c,*this);
           assert(index==int(R.size()));
       }
       cout<<"Signed";
       for(auto t:totals)cout<<" "<<t;
       cout<<endl;
    }
};

// Gram entries on P off induction. Test all principal minors up to
// n=1,2,3 columns, multiplying the Gram by c=4+eig.
using G3=array<array<ll,3>,3>;
struct Gspec{
 G3 M[7]{};
 Gspec(Signed h){
    for(int l=0;l<6;l++){
       ll a=h.a[l],b=h.b[l],x=h.X[l],y=h.Y[l];
       M[l]={{{8*(32*a-x*x),-16*x*y,32*b*x},{-16*x*y,32*(32*b-y*y),-64*a*y},{32*b*x,-64*a*y,128*a*b}}};
    }
    int t=h.t,r=h.r,v=h.v,n=2*t-v,y=2*n-32;
    M[6]={{{128*(t+r)-8*r*r,8*r*(32-v),8*r*(32-y)},{8*r*(32-v),8*(32*n-v*v),8*v*(32-y)},{8*r*(32-y),8*v*(32-y),8*(1024-y*y)}}};
 }
 bool test(int l,int c,int x,int z,int u,int n)const{
    ll w[3]={x,z,u};G3 A{};
    for(int i=0;i<n;i++){
       for(int j=0;j<n;j++)A[i][j]=M[l][i][j]*c-64*w[i]*w[j];
       if(A[i][i]<0)return false;
       for(int j=0;j<i;j++)if(A[i][i]*A[j][j]<A[i][j]*A[i][j])return false;
    }
    if(n==3){
       __int128 det=0;
       for(int i=0;i<3;i++){
          int j=(i+1)%3,k=(i+2)%3;
          det+=__int128(A[0][i])*(A[1][j]*A[2][k]-A[1][k]*A[2][j]);
       }
       if(det<0)return false;
    }
    return true;
 }
};
// Lift x to z,u, testing each enlarged Gram before descending.
struct Triple {
 const Check&C;const Check::Remaining&R;Gspec B;
 Tuple s{},z{},u0{};
 array<int,21> val{};
 int g[5]{},threshold=0,t4=0;
 vector<pair<Tuple,Tuple>> found;
 bool all;
 Triple(const Check&C,const Check::Remaining&R,Tuple e,bool all=false):C(C),R(R),B(C.h),s(e),all(all){
    for(int l=0;l<7;l++){
       val[l+12]=R.x[l];
       if(l==i||l==k)val[u(l)]=64;
       else g[u(l)]=l;
       s[l]+=4;
    }
    threshold=R.n+(PS::sval(C.s.S.P[1].p[0].divide(11))>2);
    t4=R.n+(PS::sval(C.s.S.P[2].p[0].divide(11))>2);
    for(int j=12;j<21;j++){
       U h=0;for(int l=j;l<21;l++)h+=C.A.G.A[j][l]*val[l];
       assert(h%M==0);
    }
    pick(11);
 }
 bool accept(){
    for(int b=0;b<8;b++){
       int h=2*u0[6]*sign(4,b)-u0[0]*sign(1,b)-u0[1]*sign(5,b);
       assert(h%4==0);
       if(PS::sval(Z{U(h/4)})<t4)return false;
    }
    found.emplace_back(z,u0);
    return !all;
 }
 bool pick(int j){
    if(j<0)return accept();
    if(j==4){
       auto m=rowC(z);
       if(PS::sval(m[0])<threshold||PS::sval(m[4])<threshold)return false;
    }
    auto&r=C.A.G.A[j];U y=0;
    for(int l=j+1;l<21;l++)y-=r[l]*U(val[l]);
    U d=r[j];if(y&(d-1))return false;
    int step=M/d,v=(y&(M-1))/d;
    int l=j>=5?j-5:g[j],p=j>=5?1:2;
    if(l==i||l==k){
       assert(j>=5);int h=-2*C.h.Y[l];
       if(rem2(v-h,step))return false;
       z[l]=val[j]=h;u0[l]=64;
       return pick(j-1);
    }
    int hi=isqrt(B.M[l][p][p]*s[l]/64),lo=-hi;
    for(int x=lo+rem2(v-lo,step);x<=hi;x+=step){
       val[j]=x;(p==1?z:u0)[l]=x;
       if(!B.test(l,s[l],R.x[l],z[l],u0[l],p+1))continue;
       if(pick(j-1))return true;
    }
    return false;
 }
};

// Joint projective data for alpha/2^r and beta. The integer key
// identifies the fourteen sums of R_h and R_h^2 at full precision.
struct Shape8 {
  F z;
  Coordinates j;
  int key;
};
struct Duo{
 Dist d;
 map<Sums,int> book;
 vector<Shape8> a,b;
 set<pair<int,Coordinates>> targets;
 set<tuple<int,Coordinates,int>> contacts;
 Duo(Basis E,int pair,int n,const Spectral&spec):d(pair){
    int j=pair%10,r=(n-2)/4;
    assert(n==2||n==6);
    for(auto&x:E)x=2*x;
    for(auto p:units(E,255)){
        auto A=coord(p->val,2,j);
        auto z=residue(divide(divide(p->val)),16);
        assert(times2(z,factor,32)==p->val);
        int k=book.try_emplace(sums(*p,2,j,255),book.size()).first->second;
        // Every relative odd scalar must be restored, here on beta.
        for(int u=1;u<16;u+=2){
            Coordinates r{(A[0]*u)%32,(A[1]*u)%32};
            b.push_back({residue(u*z,16),r,k});
            targets.insert({k,r});contacts.emplace(k,r,p->code);
        }
    }
    if(b.empty())return;
    auto R=six120::strip(kernel(E,254),2);
    // Divide by 2: first divide by rho^4 with four
    // integrality cuts, then multiply by rho^4/2.
    if(r){
       for(int u=0;u<4;u++)cut(R);
       F b=half(prod(factor,factor));for(auto&x:R)x=times2(x,b,six120::P);
    }
    F w=(1<<r)*factor;
    Slice S(R,2);
    S.each([&](F z){
       z=residue(z,16);
       auto u=wave120::colour(z);
       int k=u.signature;
       if(k<=0||k==2||k==j)return false;
       if(k<=7&&spec.removes({0,k,0,0}))return false;
       Point p(z,u);auto r=coord(times2(z,w,32),2,j);
       auto it=book.find(sums(p,2,j,254));
       if(it==book.end()||!targets.count({it->second,r}))return false;
       if(k<=7&&spec.removes({0,k,0,1})){
          if(!contacts.count({it->second,r,u.code}))return false;
       }
       a.push_back({z,r,it->second});
       return false;
    });
 }
};

// Encode f and f^2 in both cosets as multiples of 16 and 8 mod 256.
static_assert(CHAR_BIT==8);
using Raw=array<unsigned char,32>;
struct Block {
   array<Raw,4> h{};
   Raw sum(Weights w)const{
       Raw r;
       for(int j=0;j<32;j++)r[j]=h[0][j]*w[0]+h[1][j]*w[1]+h[2][j]*w[2]+h[3][j]*w[3];
       return r;
   }
   bool zero(Weights w)const{
       for(int j=0;j<32;j++)
           if((h[0][j]*w[0]+h[1][j]*w[1]+h[2][j]*w[2]+h[3][j]*w[3])&255)return false;
       return true;
   }
   bool operator<(const Block&b)const{return h<b.h;}
};
struct Func8{
 Basis p;
 Func8(Tuple x,int r,bool vacuum){
    Mat c=rowC(x,vacuum);
    for(int g=0;g<8;g++){
       F y=four120::Space::cv(c[g].divide(r));
       y=divide(divide(y));assert(res(y)==1);
       p[g]=times2(ratio[g],power(residue(y,16),95,16),16);
    }
    for(int g=0;g<8;g++)assert(p[g]==residue(act(g&3,p[g&4]),16));
 }
 Block get(const Dist&d,F z){
    Block u{};
    F a[2],b[2];
    for(int g=0;g<2;g++){
       a[g]=times2(p[4*g],act(4*g,z),16);
       b[g]=times2(a[g],a[g],32);
    }
    for(int pos=0;pos<4;pos++)for(int side=0;side<2;side++){
       int g=d.H[pos]^(side?d.shift:0);
       auto x0=act(g&3,a[g/4]),x1=act(g&3,b[g/4]);
       for(int k=0;k<8;k++){
          u.h[pos][8*side+k]=16*x0[k];
          u.h[pos][8*side+16+k]=8*x1[k];
       }
    }
    return u;
 }
};
using PairKey=tuple<int,Coordinates,Raw>;
struct TabB{
 map<PairKey,set<Raw>> M;
 TabB(const Duo&D,Tuple x){
    Func8 f(x,0,true);
    for(auto&p:D.b){
        auto A=f.get(D.d,p.z);
        M[{p.key,p.j,A.sum({7,-1,-1,-1})}].insert(A.sum({-3,1,1,1}));
    }
 }
};
struct TabA{
 map<PairKey,set<Block>> M;
 TabA(const Duo&D,Tuple x,int n){
    Func8 f(x,(n-2)/4,false);
    for(auto&p:D.a){
        auto A=f.get(D.d,p.z);
        M[{p.key,p.j,A.sum({1,1,1,1})}].insert(A);
    }
 }
};

// The keys are the exact tuples of residues. Caches are cleared
// on each new order. The profile is used for the angular cuts.
struct Nonunit:Replay{
 map<Profile,Spectral> table;
 int lastid=-1;
 Nonunit(){
   for(string f:{"octmultiregular.txt","octmultieightgroup.txt"}){
      ifstream in(f);assert(in);Reduction t(in);
      for(auto&[p,v]:t.table)for(auto&u:v.cuts)table[p].cuts.insert(u);
   }
 }
 using Key=tuple<int,Basis,int,Profile>;
 map<Key,unique_ptr<Duo>> Q;
 // Use a unique integer for each distinct Duo during an order.
 map<Key,int> ids;
 map<pair<int,Tuple>,unique_ptr<TabA>> A;
 map<pair<int,Tuple>,unique_ptr<TabB>> B;
 ll match=0,hit=0,base=0,trials=0,keys=0;
 set<int> orders;
 void report(const Assignment&s,Check&C,const Check::Remaining&R)override{
   map<Tuple,bool> H;
   vector<Spect> kept;
   for(auto&m:R.R){
      auto[it,f]=H.try_emplace(m.eig);
      if(f)it->second=!Triple(C,R,m.eig).found.empty();
      if(it->second)kept.push_back(m);
   }
   if(kept.empty())return;
   ++match;orders.insert(s.id);assert(R.n==6);
   if(lastid!=s.id){A.clear();B.clear();Q.clear();ids.clear();lastid=s.id;}
   auto p=reg120::profile(ptr->at(index-1));auto&spec=table[p];
   Key k{d->pair,s.E,R.n,p};
   int id=ids.try_emplace(k,ids.size()).first->second;
   auto&D=Q[k];
   if(!D)D=make_unique<Duo>(s.E,d->pair,R.n,spec);
   if(D->a.empty())return;
   auto&T=A[{id,R.x}];if(!T)T=make_unique<TabA>(*D,R.x,R.n);
   auto&U=B[{id,C.h.X}];if(!U)U=make_unique<TabB>(*D,C.h.X);
   bool a0=false,b0=false;
   for(auto&[key,tar]:U->M){
      ++keys;auto it=T->M.find(key);if(it==T->M.end())continue;
      a0=true;
      for(auto&x:it->second)for(auto&w:kept){
         ++trials;
         if(x.zero(w.y)&&tar.count(x.sum(w.w)))b0=true;
      }
   }
   base+=a0;hit+=b0;
 }
 void finish(){
    cout<<"Lifted "<<match<<" "<<orders.size()<<" "<<base<<" "<<hit<<" "
        <<trials<<" "<<keys<<endl;
    assert(!hit);
 }
};
}
#ifndef OCTMULTIEIGHTGROUP_INCLUDE
int main(int n,char**c){
    assert(n==2);
    low120::init();short120::setup_short();
    ifstream in(c[1]);assert(in);
    auto O=basefour::orders(5,2);assert(O.size()==7418);
    short120::Pre pre(2);pre.collect(in,O);
    short120::Nonunit v;v.run(pre,O);v.finish();
}
#endif
