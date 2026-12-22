// Nonintegral first columns, companion seven at valuation seven.
// C++17, assertions enabled. Projection catalog, exceptional lifts
// from octmultiintegralpair, and destination for retained lifts.
#define OCTMULTIINTEGRALPAIR_INCLUDE
#include "octmultiintegralpair.cc"
namespace halfrow120 {
using namespace adj120;
// Tag = (s,2a,2b,h,n). For eight positions h=0, all
// nonconstant modes, all eight translates.
constexpr F budget{4096,7680,4096,8192,8192,4096,2016,32};
struct HRows:System{
   Tag t;
   F x{},bounds{};
   Coordinates&saved;
   HRows(const System&B,Tag t,Coordinates&saved)
        :System(B),t(t),saved(saved){
      auto[s,a,b,h,n]=t;
      for(int i=0;i<7;i++){
         if(!(section120::mask(t)>>label[i]&1))for(int j=0;j<3;j++)vanish(i+7*j);
         bounds[i]=isqrt(budget[i]/s);
      }
      Row u{};u[19]=a;u[16]=U(-b);T.add(u);
      // Eliminate everything except x and u_8.
      Tri<N> R(m);
      for(auto v:T.A){
         Row w{};int k=0;
         for(int i=7;i<N;i++)if(i!=16)w[k++]=v[i];
         assert(k==13);
         for(int i=0;i<7;i++)w[19-i]=v[i];
         w[20]=v[16];R.add(w);
      }
      R.reduce();T=R;
      if(32*a%int(m/T.A[20][20])==0)rec(0);
   }
   void rec(int i){
      int s=t[0],a=t[1],b=t[2];
      if(i==7){
         auto p=local_row(x);int k=PS::sval(p[0]);
         if(k>=20||k!=PS::sval(p[4]))return;
         for(int u:{a+b,a-b})if(u&&k>=4*(3+ord2(abs(u))))return;
         t[4]=k;
         saved.emplace_back(t,x);
         return;
      }
      auto&r=T.A[19-i];U y=U(-32*a)*r[20];
      for(int k=0;k<i;k++)y-=r[19-k]*U(x[k]);
      y&=m-1;
      int q=r[19-i];if(y%q)return;
      int d=m/q,lim=bounds[i],u=-lim+rem2(int(y/q)+lim,d);
      for(x[i]=u;x[i]<=lim;x[i]+=d){
         int z=x[i];
         if(i==2&&4*s*z*z>(32-s*a*a)*512)continue;
         rec(i+1);
      }
   }
};

Coordinates candidates(const System&u){
  Coordinates T;
  for(int s:{1,2,4,8})for(int a=1;a<=4;a++)for(int b=(a&1);b<=4;b+=2)for(int h=0;h<8;h++){
      if(s*a*a>32||s*b*b>32||((a&1)==0&&(s*a*a==32||s*b*b==32)))continue;
      if(s==1&&(b||h))continue;
      if(s==2&&(!h||h==2||(b&&h!=7)))continue;
      if(s==4&&(!h||(b&&sign(h,5)<0)))continue;
      if(s==8&&h)continue;
      HRows(u,{s,a,b,h,0},T);
  }
  Coordinates ans;
  for(auto&[t,x]:T)if(canonical(x,7,t[2]))ans.push_back({t,x});
  return ans;
}
vector<int> repsh(Tag t){
    if(t[0]==8)return {0,1,2,3,4,5,6,7};
    return reps(t);
}
// The local ratio coordinates, then twelve fixed linear combinations
// of the off-induction moment residues modulo 32.
using Digest=array<uint8_t,12>;
struct Local{
   Tag t;
   F x,score{};
   Digest code{};
   bool nonzero=false;
   int cost,dx,dy;
   Local(Tag t,F x):t(t),x(x){
      auto[s,a,b,h,n]=t;
      cost=s*a*a;dx=s*a*x[2];dy=s*b*x[5];
      assert(cost==4||cost==8||cost==16);
      for(int i=0;i<7;i++)score[i]=s*x[i]*x[i];
      score[7]=s*b*b;
      // Some x must be nonzero at a mode trivial on 5.
      for(int i=0;i<7;i++)if(x[i]&&sign(5,label[i])>0)nonzero=true;
      auto C=local_row(x);
      for(auto&z:C)z=four120::Pair::shrink(z,n);
      for(int g:repsh(t)){
         int w=a*(a+b*sign(g,5))/2;
         if(!w)continue;
         auto q=C[g].inv();array<U,28>v{};int k=0;
         for(int j=1;j<8;j++){
            auto d=C[g^j]*q-Z{U(sign(4,j))};
            for(U z:{d.a,d.b,d.c,d.d}){assert(!(z&1));v[k++]=z/2;}
         }
         U key=527219;
         auto emit=[&](U z){for(auto&r:code){key=1664525*key+1013904223;r=(r+z*(key>>27))&31;}};
         for(int i=0;i<28;i++){
            emit(w*v[i]);
            for(int j=0;j<=i;j++)emit(2*w*v[i]*v[j]);
            emit(4*w*v[i]*v[i]*v[i]);
         }
      }
   }
};
struct Side{
   int dx=0,dy=0;
   F score{};
   Digest code{};
   bool half=false,nonzero=false;
   vector<int> index;
   bool append(int j,const Local&l){
      for(int i=0;i<8;i++)if((score[i]+=l.score[i])>budget[i])return false;
      for(int i=0;i<12;i++)code[i]=(code[i]+l.code[i])&31;
      dx+=l.dx;dy+=l.dy;half|=l.t[1]&1;nonzero|=l.nonzero;
      index.push_back(j);return true;
   }
   bool compatible(const Side&s)const{
      if(!(half||s.half)||!(nonzero||s.nonzero))return false;
      F q=budget-score-s.score;
      if(*min_element(q.begin(),q.end())<0)return false;
      int y=dy+s.dy;
      return y*y<=q[5]*q[7];
   }
};
struct Halves{
   vector<Local>L;
   using Key=pair<int,Digest>;
   map<Key,vector<Side>> M;
   void rec(const Side&u,int cost,int start){
      if(!cost){M[{u.dx,u.code}].push_back(u);return;}
      for(int i=start;i<int(L.size());i++)if(L[i].cost<=cost){
         Side v=u;
         if(v.append(i,L[i]))rec(v,cost-L[i].cost,i);
      }
   }
   explicit Halves(const System&u){
      for(auto&[t,x]:candidates(u)){
         int n=t[4];
         auto C=local_row(x);
         auto p=four120::Pair::shrink(C[0],n);
         bool ok=true;
         for(auto&c:C)if(!(four120::Pair::shrink(c,n)-p).div(2))ok=false;
         if(!ok)continue;
         assert(t[0]>1);
         L.emplace_back(t,x);
      }
      rec({},16,0);
   }
   set<vector<int>> lists(){
      set<vector<int>> R;
      for(auto&[k,v]:M){
         auto [a,h]=k;for(auto&r:h)r=(-r)&31;
         Key w{-a,h};if(w<k)continue;
         auto i=M.find(w);if(i==M.end())continue;
         for(auto&r:v)for(auto&s:i->second)if(r.compatible(s)){
            auto l=r.index;
            l.insert(l.end(),s.index.begin(),s.index.end());
            sort(l.begin(),l.end());R.insert(l);
         }
      }
      return R;
   }
};
// The eight projected global ratio moments modulo 16.
using Word=uint64_t;
struct Cov{
  static constexpr Word mask=0x0f0f0f0f0f0f0f0fULL;
  static Word add(Word x,Word y){return (x+y)&mask;}
  static Word neg(Word x){return (0x1010101010101010ULL-x)&mask;}
  static Word pack(const array<U,8>&x){Word h=0;for(auto y:x)h=256*h+(y&15);return h;}
  static Word run(const F&z,Tag t){
      auto [s,a,b,h,n]=t;
      auto u=power(z,95,16);
      array<F,4>d;
      for(int i=0;i<4;i++){
         int r=i<3?1<<i:5;d[i]=times2(act(r,z),u,16)-sign(r,4)*::one;
      }
      array<U,8>total{};
      auto reps=repsh(t);
      for(int g:reps){
         assert(find(reps.begin(),reps.end(),g^2)!=reps.end());
         int w=a*(a+b*sign(g,5))/2;if(!w)continue;
         array<U,32>p{};int k=0;
         for(auto&y:d)for(int x:residue(act(g,y),32)){
              assert(x%2==0);p[k++]=x/2;
         }
         U key=4975573;
         auto emit=[&](U y){for(auto&r:total){key=1664525*key+1013904223;r+=y*(key>>28);}};
         for(int i=0;i<32;i++){
            emit(w*p[i]);for(int j=0;j<=i;j++)emit(w*p[i]*p[j]);
         }
      }
      return pack(total);
  }
};
struct Global{
 using Bag=map<Word,int>;
 map<Tag,Bag>G;
 map<Plan,Bag>sets;
 map<Plan,bool>done;
 Basis W;
 explicit Global(const Basis&E):W(doubled(E)){
    induction(W).each([&](F z){
       if(!six120::C.good(z,0,true))return false;
       assert(residue(z,2)==::one&&rem2(8*radical(residue(z,16))[4],128)==64);
       return false;
    });
 }
 // Bits 0..3 give the possible J_2 contributions in units of 32
 // modulo 128. Bits 4..7 do the same when the coefficient test at
 // three also passes on at least one term.
 const Bag& atom(Tag t){
    auto[it,b]=G.try_emplace(t);auto&V=it->second;if(!b)return V;
    auto [s,a,m,h,n]=t;
    assert(s>=2&&n%4==0);
    auto R=kernel(W,section120::mask(t));for(int i=0;i<n;i++)cut(R);
    auto q=power(half(prod(prod(rho,rho),prod(rho,rho))),n/4,16);
    Slice(R,n).each([&](F x){
       auto z=normal(times2(q,residue(x,16),16),16);
       if(residue(z,2)!=::one||!six120::C.good(z,0,false))return false;
       auto p=profile(z,0,false);assert(p);
       int l=leading2(p->first,p->second);
       int c=(s*a/2)*(1<<(n/4));
       assert(c>=4);
       int j=c*radical(z)[4];assert(j%32==0);
       auto&v=V[Cov::run(z,t)];
       for(int k=1;k<4;k+=2)for(int d:{0,16}){
           int r=rem2(k*j+c*d,128)/32;
           v|=1<<(r+4*l);
       }
       return false;
    });
    return V;
 }
 static int join(int x,int y){
    int v=0;
    for(int i=0;i<8;i++)if(x>>i&1)for(int j=0;j<8;j++)if(y>>j&1)v|=1<<(((i|j)&4)|((i+j)&3));
    return v;
 }
 const Bag& sub(Plan p){
    if(p.size()==1)return atom(p.front());
    auto[it,b]=sets.try_emplace(p);auto&V=it->second;if(!b)return V;
    Tag t=p.back();p.pop_back();auto&A=atom(t);auto&B=sub(p);
    for(auto&[k,u]:A)for(auto&[h,v]:B)V[Cov::add(k,h)]|=join(u,v);
    return V;
 }
 bool test(const Plan&p){
    auto[it,b]=done.try_emplace(p,false);if(!b)return it->second;
    auto q=p;int n=int(q.size());Plan A,B;
    for(int k=n-1;k>=0;k--)((n-1-k)%2==0?A:B).push_back(q[k]);
    auto&X=sub(A);auto&Y=sub(B);
    for(auto[k,u]:X){auto j=Y.find(Cov::neg(k));if(j!=Y.end()&&(join(u,j->second)&64))return it->second=true;}
    return false;
 }
};
// Delta coefficients of the induction rows for the coordinate
// at i of lambda_5. Check the two cosets of H.
void delta(const LowRecord&r,const Signed&a){
   auto C=local_row(mirror120::column(r,a));
   assert((C[0]-Z{1}).div(2));
   for(int i:{0,1}){
       U d=0;
       for(int g:{0,2,5,7}){
           U q=(C[g^i^5]*C[g^i].inv()).c;
           d+=q*U(g?-1:3);
       }
       assert((d&31)==16);
   }
}
const pair<Tag,F> big{{4,2,0,6,8},{0,-32,0,0,0,0,-8}},
                  small{{8,1,1,0,8},{0,0,0,0,0,0,-8}};
void inspect(const Basis&E,const System&u){
   Halves A(u);
   auto L=A.lists();

   Global C(E);
   int lives=0;
   for(auto&v:L){
      Plan t;vector<pair<Tag,F>> p;
      for(int i:v){
         auto&z=A.L[i];
         assert(z.t[4]%4==0);
         assert((local_row(z.x)[0].divide(z.t[4]/4)-Z{1}).div(2));
         t.push_back(z.t);
         p.emplace_back(z.t,z.x);
      }
      sort(t.begin(),t.end());
      if(!C.test(t))continue;
      sort(p.begin(),p.end());
      assert((p==vector<pair<Tag,F>>{big,small,small}));
      lives++;
   }
   assert(lives==1);
}
void run(const char*file,const char*src,const char*dest){
   low120::init();
   second120::normalizer=prod(global120::generators[4],global120::generators[4]);
   auto L=catalog(file);auto O=basefour::orders(5,0);
   Clip C;
   set<pair<int,Basis>> seen;
   set<int> proj;
   ifstream f(src,ios::binary);
   ofstream o(dest,ios::binary);
   assert(f&&o);
   Signed a;int n=0,k=0;
   while(a.read(f)){
      ++n;
      auto&r=L.at(a.pos-1);auto&p=r.p;
      assert(other(p)==7&&p[12]==D/2&&!p[13]);
      assert(p[9]==D&&(p[8]==-10*2048||p[8]==-14*2048));
      assert(!p[10]&&!p[11]&&!(p[4]||p[5])&&p[3]==D/2&&p[6]==D/2);
      assert((abs(a.xy[1])==8||abs(a.xy[1])==24)&&!a.xy[2]&&!a.xy[5]);
      delta(r,a);
      auto R=halfsign120::cut2(C.E.at(C.tighten(r,a,7)));
      auto z=split120::column(r,a,0);
      auto P=split120::scale(R,z,32);
      assert(P.contains(split120::column(r,a,1)));
      for(int g=0;g<8;g++)assert(P.contains(act(g,z)));
      auto B=split120::dual(P);
      if(seen.insert({r.id,B}).second){
          assert(Check(B).allowed>>7&1);
          System u;u.parity(O.at(r.id),B);u.known(p);inspect(B,u);
      }
      if(abs(a.xy[1])==8&&p[8]==-10*2048){
         ++k;proj.insert(a.pos);a.write(o);
      }
   }
   o.close();assert(f.eof()&&o&&n==72);
   cout<<"Half rows "<<seen.size()<<" "<<k<<" "<<proj.size()<<endl;
}
}
#ifndef OCTMULTIHALFROW_INCLUDE
int main(int n,char**v){
   assert(n==4);halfrow120::run(v[1],v[2],v[3]);
}
#endif
