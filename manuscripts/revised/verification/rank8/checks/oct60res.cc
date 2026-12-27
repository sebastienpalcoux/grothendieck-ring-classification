// Conductor 60, h=16, class 1670. Exact arithmetic modulo 4096.
// Run with the input of oct60gram.py, assertions enabled.
#ifndef OCT60_RES_NO_BASE
#define OCT60_ANGLE_EXTRA
#define OCT60_SEVEN_EXTRA
#include "oct60seven.cc"
#include "oct60angle.cc"
#endif
#include <unordered_set>

namespace res1670 {
using namespace gg;
constexpr int BITS=12, MODL=1<<BITS;
using Word=uint16_t;
using RowV=vector<Word>;
Ga gx(Ga a, Ga b){return (a*b).red(MODL);}
void lin(RowV&r,int c,const RowV&x,int j=0){
  for(int i=j;i<(int)r.size();i++)r[i]=Word(r[i]+c*x[i]);
}
void replace(RowV&r,int c,int j=0){
  for(int i=j;i<(int)r.size();i++)r[i]=Word(c*r[i]);
}
// Insert rows over Z/4096. With a nonunit leading entry also insert
// its annihilator multiple. The stored pivots are powers of two.
struct Lattice {
 vector<RowV> x;
 vector<int> p;

 explicit Lattice(int D):x(D){}
 bool test(RowV v,bool redonly=false){
    int n=v.size();assert(n==int(x.size()));
    for(int i=0;i<n;i++){
        int a=v[i]&(MODL-1);
        if(!a)continue;
        int lo=a&-a;
        auto& r=x[i];
        if(!r.empty()&&lo>=r[i]){
           lin(v,-a/r[i],r,i);continue;
        }
        if(redonly)return false;
        if(r.empty()){
           replace(v,rem(invodd(a/lo),MODL),i);
           v[i]=lo;
           r=move(v);p.push_back(i);
           if(lo>1){
              v=r;replace(v,MODL/lo,i);
              continue;
           }
           return true;
        }
        replace(v,rem(invodd(a/lo),MODL),i);v[i]=lo;
        r.swap(v);
        lin(v,-(v[i]/lo),r,i);
    }
    return true;
 }
};
Gs ratios(const Gs&c){
 Gs t;Ga y=c[0].inv();int b=y.norm(),h=b&-b;
 for(int i=0;i<8;i++){
   auto v=c[i]*y;
   assert(v.zero(h));
   t[i]=(Ga{v.a/h,v.b/h}*rem(invodd(b/h),MODL)).red(MODL);
 }
 return t;
}
using SetRow=vector<Gs>;
// Monomials of degrees 3 through degree, then weighted rotations for
// the supported subspaces at two, at both two and four, and at four.
RowV moment(const SetRow&o,const Regular&w,bool ind,int degree=4){
 RowV v;
 bool init=true;
 for(int g=0;g<int(o.size());g++){
    auto& c=o[g];Gs t=ratios(c);int k=0;
    auto put=[&](int a){
      if(init)v.push_back(0);
      v[k]=Word(v[k]+a); k++;
    };
    auto rec=[&](auto&&self,Ga p,int j,int n)->void{
       if(n>=3)put(4*p.a);
       if(n>=degree)return;
       for(int h=j;h<8;h++)self(self,gx(p,t[h]),h,n+1);
    };
    rec(rec,c[0]*c[0],1,0);
    for(auto& e:testbasis[w.ms[1]]){
      if(!ind&&all_of(e.begin()+1,e.end(),[&](int a){return a==e[0];})){
        for(int i=0;i<2;i++)for(int h=1;h<8;h++)for(int f=0;f<8;f+=2)put(0);
        continue;
      }
      Ga eC{},eV{};
      for(int i=0;i<8;i++)if(e[i]){
        eC=eC+c[i].inv()*e[i];
        if(ind)eV=eV+w.a[1][dd[i][g]].inv()*e[i];
      }
      for(int pass=0;pass<2;pass++)for(int h=1;h<8;h++){
        Ga f=t[h];if(pass)f=gx(f,f);
        Ga u=gx(gx(f,f),eC),b=gx(f,eV);
        for(int i=0;i<8;i+=2){
          Ga z=gx(u,c[i]);
          if(ind)z=z-gx(b,w.a[1][dd[i][g]]);
          put(2*z.a);
        }
      }
    }
    for(auto& e:testbasis[w.ms[1]&w.ms[2]]){
      Ga eC{},eV{},eJ{};
      for(int i=0;i<8;i++)if(e[i]){
        eC=eC+c[i].inv()*e[i];
        if(ind){
          eV=eV+w.a[1][dd[i][g]].inv()*e[i];
          eJ=eJ+w.a[2][dd[i][g]].inv()*e[i];
        }
      }
      for(int h=1;h<8;h++){
        Ga f=t[h],f2=gx(f,f);
        Ga u=gx(gx(f2,f2),eC),b=gx(f2,eV),y=gx(f,eJ);
        for(int i=0;i<8;i+=2){
          Ga z=gx(u,c[i]);
          if(ind)z=z+gx(b,w.a[1][dd[i][g]])-gx(y,w.a[2][dd[i][g]])*2;
          put(z.a);
        }
      }
    }

    for(auto& e:testbasis[w.ms[2]]){
      Ga eC{},eJ{};
      for(int i=0;i<8;i++)if(e[i]){
        eC=eC+c[i].inv()*e[i];
        if(ind)eJ=eJ+w.a[2][dd[i][g]].inv()*e[i];
      }
      for(int h=1;h<8;h++){
        Ga f=t[h],f2=gx(f,f);
        Ga u=gx(gx(f2,f2),eC),y=gx(f,eJ);
        for(int i=0;i<8;i+=2){
          Ga z=gx(u,c[i]);
          if(ind){
             Ga r=gx(y,w.a[2][dd[i][g]]);
             z.a-=r.a+r.b;
          }
          put(2*z.a);
        }
      }
    }
    init=false;
 }
 return v;
}
SetRow indrows(const Regular&w){
 SetRow R(8);
 for(int g=0;g<8;g++)for(int i=0;i<8;i++)R[g][i]=w.a[0][dd[i][g]];
 return R;
}
bool linear(const Regular&w,array<Shell,7>&S,int degree=4){
 RowV y=moment(indrows(w),w,true,degree);
 int n=y.size();y.resize(n+35);
 Lattice L(n+35);
 for(int l=0;l<7;l++){
    int f=l==4||l==5?2:1;
    for(int k=0;k<5;k++){
       if(S[l].cost[k]%8)return false;
       y[n+l*5+k]=-S[l].cost[k]*f/8;
    }
    for(auto p:S[l].rows){
       RowV x=moment(p->rows,w,false,degree);
       x.resize(n+35);
       for(int k=0;k<5;k++){
          assert(p->cost[k]%8==0);
          x[n+l*5+k]=p->cost[k]/8;
       }
       L.test(move(x));
    }
 }
 return L.test(y,true);
}
constexpr int Nsig=72;
struct Key {
    Word x[Nsig];
    bool operator==(const Key&b)const{
       for(int i=0;i<Nsig;i++)if(x[i]!=b.x[i])return false;
       return true;
    }
    Key operator+(const Key&b)const{
       Key z;
       for(int i=0;i<Nsig;i++)z.x[i]=(x[i]+b.x[i])&(MODL-1);
       return z;
    }
    Key operator-(const Key&b)const{
       Key z;
       for(int i=0;i<Nsig;i++)z.x[i]=(x[i]-b.x[i])&(MODL-1);
       return z;
    }
};
struct Hash {
   size_t operator()(const Key&x)const{
     size_t h=12345;
     for(int i=0;i<Nsig;i+=4){
       uint64_t z=uint64_t(x.x[i])+(uint64_t(x.x[i+1])<<16)+(uint64_t(x.x[i+2])<<32)+(uint64_t(x.x[i+3])<<48);
       h=(h*0x5deece66dULL)^(z+0x9e3779b97f4a7c15ULL);
     }
     h^=h>>33;h*=0xff51afd7ed558ccdULL;h^=h>>33;return h;
   }
};
using Set=unordered_set<Key,Hash>;
using Siglist=vector<Key>;
struct Available{
 D5 cost;
 Key q;
};
// Place each orbit at its first active coordinate in a common
// ordering. Fill the costs by multisets, one coordinate at a time.
struct Build{
 vector<Available> cv;
 Set out;
 vector<int> lead;

 array<int,6> st{};
 void order(){
   int mask=31;
   for(int t=0;t<5;t++){
      int best=-1,bcnt=10000000;
      for(int l=0;l<5;l++)if(mask>>l&1){
         int s=0;
         for(int k=st[t];k<int(cv.size());k++)if(cv[k].cost[l])s++;
         if(s<bcnt)best=l,bcnt=s;
      }
      mask^=1<<best;lead.push_back(best);
      int j=st[t];
      for(int k=j;k<int(cv.size());k++)if(cv[k].cost[best])swap(cv[j++],cv[k]);
      st[t+1]=j;
      sort(cv.begin()+st[t],cv.begin()+j,[best](const Available&a,const Available&b){return a.cost[best]>b.cost[best];});
   }
 }
 void visit(D5 cap,int t,int j,const Key&u){
    while(t<5&&!cap[lead[t]])j=st[++t];
    if(t==5){out.insert(u);return;}
    for(int k=j;k<st[t+1];k++){
       const auto& p=cv[k];
       if(below(p.cost,cap))visit(minus5(cap,p.cost),t,k,u+p.q);
    }
 }
};
// A coordinate projection is enough for exclusion. Work with up to
// 72 pivot positions of the residue lattice, preserving insertion order.
struct Solver {

 array<Siglist,9> M;
 Key y;
 bool build(const Regular&w,array<Shell,7>&sh,int degree=4){
   map<const Orbit*,RowV> meta;
   RowV goal=moment(indrows(w),w,true,degree);
   Lattice L(goal.size());
   for(auto& v:sh)for(auto p:v.rows){
     if(meta.count(p))continue;
     RowV a=moment(p->rows,w,false,degree);
     L.test(a);meta.emplace(p,move(a));
   }
   auto signature=[&](const RowV&r){
       Key a{};
       for(int l=0;l<min(Nsig,int(L.p.size()));l++)a.x[l]=r[L.p[l]]&(MODL-1);
       return a;
   };
   y=Key{}-signature(goal);

   for(auto& v:sh){
       Build b;
       for(auto p:v.rows)b.cv.push_back({p->cost,signature(meta.at(p))});
       b.order();b.visit(v.cost,0,0,Key{});
       M[v.type].assign(b.out.begin(),b.out.end());

       if(b.out.empty())return false;
   }
   M[7]=M[4];M[8]=M[5];return true;
 }
 bool meet()const{
   // Relax one phase at a time, keeping the largest list exact.
   int big=0;
   for(int j=1;j<9;j++)if(M[j].size()>M[big].size())big=j;
   Lattice L(Nsig);
   Key want=y;
   auto row=[](Key k){return RowV(k.x,k.x+Nsig);};
   for(int j=0;j<9;j++)if(j!=big){
      want=want-M[j][0];
      for(auto&v:M[j])L.test(row(v-M[j][0]));
   }
   bool possible=false;
   for(auto&v:M[big])if(L.test(row(want-v),true)){possible=true;break;}
   if(!possible)return false;
   int bm=0;ll best=(1LL<<60);
   for(int a=0;a<256;a++){
      ll n[2]={1,1};
      for(int j=0;j<9;j++){
         ll& k=n[a>>j&1];if(k<=best&&k<=10000000000LL)k*=ll(M[j].size());
      }
      if(n[1]<=n[0]&&n[0]<best)best=n[0],bm=a;
      if(n[0]<n[1]&&n[1]<best)best=n[1],bm=511-a;
   }

   assert(best<=4500000);
   Set side;
   auto rec=[&](auto&&self,int i,int mask,const Key&z,bool store)->bool{
      while(i<9&&!(mask>>i&1))i++;
      if(i==9){
         if(!store)return side.count(z);
         side.insert(z);return false;
      }
      for(auto&v:M[i])if(self(self,i+1,mask,store?z+v:z-v,store))return true;
      return false;
   };
   rec(rec,0,bm,Key{},true);return rec(rec,0,511-bm,y,false);
 }
};

#ifndef OCT60_RES_NO_BASE
struct Select{
   vector<Z> list;
   bool missing=false;
   void operator()(const Basis&,const Regular&,const Z&z,array<ll,12>&){
      if(z[R]==P||!z[T]||!z[T+1]||!z[T+4])return;
      if(missing!=(!z[T+2]||!z[T+3]))return;
      list.push_back(z);
   }
};
using Counts=array<int,3>;
Counts solve_order(int j,const Basis&H,bool missing=false){
   Select all;
   all.missing=missing;
   oct60scan::run(H,all);
   D5 cap{};cap.fill(2048);
   auto orbits=angle60::enumerate(H,cap,true);
   Counts ct{};
   for(auto&z:all.list){
      ++ct[0];
      Regular w;assert(w.setup(z,5));
      auto sh=shells(z,32);
      if(sh[0].cost[0]<0)continue;
      for(const auto&u:orbits){
         auto& p=u.orbit;
         int m=0;
         for(auto&L:sh)if(below(p.cost,L.cost))m|=1<<L.type;
         if(m&&accepts(p,w))for(auto&L:sh)if(m>>L.type&1)L.rows.push_back(&p);
      }
      if(!linear(w,sh))continue;
      ++ct[1];
      if(j!=59){
         Solver A;
         if(!A.build(w,sh)||!A.meet())continue;
      }
      ++ct[2];
   }
   return ct;
}
void check(){
   seven60::init();
   int j=0;
   for(auto& [H,codes]:orders)if(index2(H)==16){
      if(set<int>{5,6,11,45,59,65}.count(j)){
         auto c=solve_order(j,H);
         cout<<j;for(int n:c)cout<<" "<<n;cout<<endl;
      }
      ++j;
   }
   assert(j==73);
}
#endif
}
#ifndef OCT60_RES_EXTRA
int main(){res1670::check();}
#endif
