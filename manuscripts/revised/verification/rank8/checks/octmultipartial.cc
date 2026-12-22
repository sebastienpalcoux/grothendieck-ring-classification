// Full row coordinates and the second vacuum column test at valuation seven.
// C++17 with assertions. Arguments are the projection catalog, the signed
// lifts and flags of octmultiproper, and two outputs in the original order.
#include "verification.hpp"
#include <unordered_map>
#ifndef OCTMULTICLIP_INCLUDE
#define OCTMULTICLIP_INCLUDE
#include "octmulticlip.cc"
#endif
namespace partial120 {
using namespace clip120;

// Reconstruct the individual positions, modulo signed translation.
F orient(F x,int g){
    for(int i=0;i<7;i++)x[i]*=sign(label[i]^2,g);
    return x;
}
bool canonical(F x,int l,int b){
    for(int g=1;g<8;g++)if(!b||sign(2^l,g)>0)
       if(orient(x,g)<x)return false;
    return true;
}
using Merge=map<Tag,vector<F>>;
Merge choices(const vector<Plan>&P,const System&u,int l,int mx){
   set<Tag>Z;
   for(auto&p:P)for(auto t:p)Z.insert(t);
   Merge L;
   set<Tag> seen;set<section120::Part>S;Coordinates v;
   for(auto t:Z){
      t[4]=0;
      if(seen.insert(t).second)section120::Rows group(u,t,l,mx,S,true,1,&v);
   }
   for(auto&[t,x]:v)if(Z.count(t)&&canonical(x,l,t[2]))L[t].push_back(x);
   return L;
}
using Mc=array<uint8_t,140>;
Mc mc(Tag t,int l,const F&x){
   auto [s,a,b,h,n]=t;
   auto p=local_row(x);
   for(auto&z:p)z=four120::Pair::shrink(z,n);
   Mc R{};
   for(int g:reps(t)){
       Z d[8];
       d[0]=Z{1};auto u=p[g].inv();
       for(int i=1;i<8;i++)d[i]=u*p[g^i]-Z{U(sign(i,4))};
       int z=0;
       for(int i=1;i<8;i++)for(int j=0;j<=i;j++){
          Z w=d[i]*d[j]*U(a*(a+b*sign(2^l,g))*(i==j?1:2));
          for(auto r:{w.a,w.b,w.c,w.d}){R[z]=(R[z]+r)&63;z++;}
       }
       assert(z==140);
   }
   return R;
}
struct Option{
   F x;
   Tag t;
   Mc moments;
   int sum;
   Option(const F&x,const Tag&t,int l):x(x),t(t),moments(mc(t,l,x)),sum(t[0]*x[2]){}
};
struct Whole{
   int l,mx,q;
   map<Tag,vector<Option>> lists;
   vector<const Option*> chosen;
   const vector<Plan>&P;
   Whole(const vector<Plan>&P,const System&u,int l,int mx):l(l),mx(mx),q(l==3?4:l==6?3:5),P(P){
      auto L=choices(P,u,l,mx);
      for(auto&[t,B]:L)for(auto&x:B)lists[t].emplace_back(x,t,l);
   }
   virtual void save(const F&sq){}
   bool rec(const Plan&p,int i,int sum,int first,F sq){
      if(i==int(p.size())){
         if(sum!=8*mx)return false;
         for(int j=0;j<int(Mc{}.size());j++){
             int h=0;for(auto x:chosen)h+=x->moments[j];if(h%64)return false;
         }
         save(sq);return true;
      }
      auto t=p[i];auto&L=lists[t];bool seen=false;
      for(int j=first;j<int(L.size());j++){
         auto&z=L[j];
         if(i+1==int(p.size())&&sum+z.sum!=8*mx)continue;
         F B=sq;bool ok=true;
         for(int k=0;k<7;k++){
            B[k]+=t[0]*z.x[k]*z.x[k];
            int m=k==2?4096-8*mx*mx:k==q?4096:k==6?4608:8192;
            if(B[k]>m){ok=false;break;}
         }
         if(!ok)continue;
         chosen.push_back(&z);
         seen|=rec(p,i+1,sum+z.sum,i+1<int(p.size())&&p[i+1]==t?j:0,B);
         chosen.pop_back();
      }
      return seen;
   }
   void run(){
      for(auto&p:P)rec(p,0,0,0,{});
   }
};

// Groups supported on the second mode alone. Enlarge by allowing
// copies of any orbit of the projected coordinates.
struct Base {
  int i,j,q;
  vector<vector<int>> masks;
  explicit Base(int l):i(2),j(l),q(l==3?4:l==6?3:5),masks(9){
     masks[1].push_back(1<<j);
     for(int g=1;g<8;g++)if(g!=j)masks[2].push_back((1<<j)|(1<<g));
     for(int h=1;h<8;h++){
        int m=0;for(int g=1;g<8;g++)if(sign(h,g^j)>0)m|=1<<g;
        masks[4].push_back(m);
     }
     masks[8].push_back(254);
  }
};
struct Rowset{
   int b=1,s,h,mx;
   F x{},bounds{};
   Base a;
   System B;
   static constexpr int m=System::m;
   using Tri21=Tri<21>;
   Tri21 T{m};
   Rowset(const System&Z,int l,int mx):mx(mx),a(l),B(Z){}
   vector<array<int,12>> rows;
  void test(int x1,int t,int k){
       h=k;s=t;b=x1;
       auto u=B;
       for(int i=0;i<7;i++){
           if(!(h>>label[i]&1))for(int j=0;j<3;j++)u.vanish(i+7*j);
           bounds[i]=isqrt((i==6?4608:(i==2||i==a.q?4096:8192))/s);
       }
       u.vanish(16);
       Tri21 R(m);
       for(auto v:u.T.A){
           System::Row w{};int k=0;
           for(int i=7;i<21;i++)if(i!=a.q+14)w[k++]=v[i];
           assert(k==13);for(int i=0;i<7;i++)w[19-i]=v[i];
           w[20]=v[a.q+14];R.add(w);
       }
       R.reduce();T=R;
       if(64*b%int(m/T.A[20][20])==0)rec(0);
   }
   void rec(int i){
      if(i==7){
         auto p=local_row(x);int k=PS::sval(p[0]);
         if(k>=20||k>=4*(4+ord2(b))||k!=PS::sval(p[4]))return;
         int m=1<<a.j;
         for(int j=0;j<7;j++)if(x[j])m|=1<<label[j];
         int u=0;
         for(int g=0;g<8;g++){
            F v=x;bool fixed=true;
            for(int j=0;j<7;j++)if(sign(label[j]^a.j,g)<0){
                v[j]=-v[j];if(v[j])fixed=false;
            }
            if(v<x)return;
            if(fixed)++u;
         }
         assert(u*s>=8);
         array<int,12> r{8/u,b,m,k};for(int j=0;j<7;j++)r[4+j]=x[j];
         rows.push_back(r);
         return;
      }
      auto&t=T.A[19-i];U y=U(-64*b)*t[20];
      for(int k=0;k<i;k++)y-=t[19-k]*U(x[k]);
      y&=m-1;int q=t[19-i];if(y%q)return;
      int d=m/q,lim=bounds[i],u=-lim+rem2(int(y/q)+lim,d);
      for(x[i]=u;x[i]<=lim;x[i]+=d){
         if(i==2&&s*x[i]*x[i]>4096-8*mx*mx)continue;
         rec(i+1);
      }
   }
  vector<array<int,12>> all(){
     for(int s:{1,2,4,8})for(int b=1;b*b*s<=8;b++)
         for(int m:a.masks[s])test(b,s,m);
     sort(rows.begin(),rows.end());
     rows.erase(unique(rows.begin(),rows.end()),rows.end());
     return rows;
  }
};

// Eight fixed linear combinations modulo 128, in separate byte lanes.
// Agreement is only a necessary condition. No injectivity is assumed.
using Hash=uint64_t;
constexpr Hash bytes=0x0101010101010101ULL,maskH=127*bytes;
Hash addh(Hash a,Hash b){return (a+b)&maskH;}
Hash subh(Hash a,Hash b){return (a+128*bytes-b)&maskH;}
Hash fingerprint(const F&x,int l,int a,int b,int n,int s){
    auto p=local_row(x);for(auto&v:p)v=four120::Pair::shrink(v,n);
    static const auto matrix=[](){
        array<array<U,8>,140> R{};U u=931572;
        for(auto&v:R)for(auto&x:v){u=u*1664525+1013904223;x=u>>25;}
        return R;
    }();
    array<U,8> code{};
    int k=a?2:l;int use=0;bool have[256]{};
    for(int g=0;g<8;g++){
       int m=0;
       for(int j=0;j<7;j++)if(x[j]&&sign(label[j]^k,g)<0)m|=1<<j;
       if(a&&b&&sign(l^2,g)<0)m|=128;
       if(have[m])continue;
       have[m]=true;use++;
       int r=a+b*sign(2^l,g);if(!r)continue;
       Z w[8];auto z=p[g].inv();w[0]=Z{1};
       for(int i=1;i<8;i++)w[i]=z*p[g^i]-Z{U(sign(i,4))};
       int u=0;
       for(int i=1;i<8;i++)for(int j=0;j<=i;j++){
          Z v=w[i]*w[j]*U(r*r*(i==j?1:2));
          for(U y:{v.a,v.b,v.c,v.d}){
             auto&row=matrix[u++];
             for(int j=0;j<8;j++)code[j]+=y*row[j];
          }
       }
    }
    assert(s%use==0);
    Hash h=0;for(auto x:code)h=h*256+((x*(s/use))&127);
    return h;
}
struct KeyX{
   Hash c=0;
   int x=0;
   KeyX operator+(const KeyX&b)const{return {addh(c,b.c),x+b.x};}
   KeyX operator-(const KeyX&b)const{return {subh(c,b.c),x-b.x};}
   bool operator==(const KeyX&b)const{return x==b.x&&c==b.c;}
};
struct HashX{
   size_t operator()(const KeyX&v)const{return v.c*23561324781ULL+v.x;}
};
struct Elem{
   KeyX k;
   F x{};
   int w=0;
};
struct Half{
   using List=unordered_map<KeyX,vector<F>,HashX>;
   List Z[9];
   vector<Elem> piece;
   static bool le(const F&a,const F&b){
      for(int i=0;i<7;i++)if(a[i]>b[i])return false;
      return true;
   }
   static void reduce(vector<F>&v,const F&x){
      for(auto&y:v)if(le(y,x))return;
      int w=0;for(auto&y:v)if(!le(x,y))v[w++]=y;
      v.resize(w);v.push_back(x);
   }
   F M{};
   void rec(int begin,int w,const KeyX&k,const F&x){
      if(!(w&1))reduce(Z[w][k],x);
      if(w>=4)return;
      for(int h=begin;h<int(piece.size());h++){
         auto&v=piece[h];
         if(w+v.w>4)break;
         F t=x+v.x;if(!le(t,M))continue;
         rec(h,w+v.w,k+v.k,t);
      }
   }
   Half(const System&u,int l,int mx,int q,F max):M(max){
      auto vec=Rowset(u,l,mx).all();
      for(auto&r:vec){
         int s=r[0],b=r[1],n=r[3];F x{},sq{};
         for(int j=0;j<7;j++){x[j]=r[4+j];sq[j]=s*x[j]*x[j];}
         if(!le(sq,M))continue;
         KeyX a{fingerprint(x,l,0,b,n,s),s*b*x[q]};
         int w=s*b*b;
         if(w==8)reduce(Z[8][a],sq);
         else piece.push_back({a,sq,w});
      }
      sort(piece.begin(),piece.end(),[](auto&x,auto&y){return x.w<y.w;});
      rec(0,0,{},{});
   }
   List K[9];
   const vector<F>& complete(int w,const KeyX&v){
      if(w<=4)return Z[w][v];
      auto[it,f]=K[w].try_emplace(v);
      auto&out=it->second;if(!f)return out;
      if(w==8){
         auto z=Z[8].find(v);
         if(z!=Z[8].end())out=z->second;
      }
      for(auto&[k,A]:Z[w-4]){
         auto z=Z[4].find(v-k);if(z==Z[4].end())continue;
         for(auto&x:A)for(auto&y:z->second){
             auto t=x+y;if(le(t,M))reduce(out,t);
         }
      }
      return out;
   }
};

// The bounds in each coordinate and the remaining mixed sum.
struct Goal{
   F B{};int h;
   Goal(int l,const LowRecord&r,const Signed&a){
      F u=mirror120::column(r,a);
      constexpr int k[]={12,13,3,5,4,6};
      for(int i=0;i<6;i++)B[i]=8*(1024-u[i]*u[i]-r.p[k[i]]/64);
      B[6]=2*(1024+r.p[9]/64+64*u[6]-4*u[6]*u[6]);
      h=u[l==3?4:l==6?3:5];
   }
   auto as()const{return tie(h,B);}
   bool operator<(const Goal&a)const{return as()<a.as();}
};
struct Run:Whole{
   map<Goal,pair<int,int>> tests;
   map<const Option*,Hash> cache;
   Half*H=nullptr;
   using Whole::Whole;
   void save(const F&sq)override{
      int w=8;KeyX z;
      for(auto u:chosen){
         auto[s,a,b,h,n]=u->t;
         w-=s*b*b;
         auto[it,f]=cache.try_emplace(u);
         if(f)it->second=fingerprint(u->x,l,a,b,n,s);
         z=z+KeyX{it->second,s*b*u->x[q]};
      }
      assert(0<=w&&w<=8&&w%2==0);
      for(auto&[t,b]:tests){
         if(!Half::le(sq,t.B)||w*(t.B[q]-sq[q])<(z.x-8*t.h)*(z.x-8*t.h))continue;
         if(b.second==2)continue;
         b.second=1;
         auto&v=H->complete(w,KeyX{0,8*t.h}-z);
         for(auto&x:v)if(Half::le(x+sq,t.B)){b.second=2;break;}
      }
   }
   void check(const System&u){
      F U{};
      for(auto&[t,c]:tests)for(int i=0;i<7;i++)U[i]=max(t.B[i],U[i]);
      Half T(u,l,mx,q,U);H=&T;
      run();H=nullptr;
   }
};

// Enforce equality in the individual Gram inequalities.
F bits(const LowRecord&r,const Signed&a,int q){
    F b{};
    for(int i:{0,1,q}){
        int y=i<2?r.p[i+12]/2048:16, x=32-y;
        if(x&&abs(a.xy[i])==x)b[i==q?2:i]=signum(a.xy[i]);
        if(y&&abs(a.xy[i+6])==y)b[3+(i==q?2:i)]=signum(a.xy[i+6]);
    }
    return b;
}
void force(System&u,const F&b,int q){
    for(int j=0;j<3;j++){
       int i=j==2?q:j;
       if(b[j]){System::Row t{};t[14+i]=1;t[i]=U(-4*b[j]);u.T.add(t);}
       if(b[3+j]){System::Row t{};t[14+i]=1;t[7+i]=U(2*b[3+j]);u.T.add(t);}
    }
}

void run(const char*catalogue,const char*file,const char*flags,
         const char*dst,const char*support){
   low120::init();
   second120::normalizer=prod(global120::generators[4],global120::generators[4]);
   auto L=catalog(catalogue);auto O=basefour::orders(5,0);
   map<tuple<int,int,F>,vector<int>> groups;
   Clip C;
   vector<Signed> lifts;
   vector<int> old,keep;
   ifstream f(file,ios::binary),g(flags,ios::binary);assert(f&&g);
   Signed a;
   while(a.read(f)){
      int k=g.get();assert(k>=0&&k<=3);
      old.push_back(k);keep.push_back(k&2);
      lifts.push_back(a);
      if(!(k&2))continue;
      auto&r=L.at(a.pos-1);auto&p=r.p;
      int l=other(p);assert(l);
      int e=C.tighten(r,a,l);
      F x{l,p[10],p[11],p[12]>0,p[13]>0,p[9]==D,
         ll(D)*((D+p[9])/2+p[8])==2LL*p[8]*p[8]};
      groups[{r.id,e,x}].push_back(int(old.size())-1);
   }
   assert(f.eof()&&g.get()<0&&old.size()==1596662);
   map<Basis,Check> allowed;
   map<pair<int,Basis>,GlobalLists> bank;
   map<int,array<int,7>> report;
   for(auto&[key,J]:groups){
      auto [id,e,x]=key;int l=x[0],mx=x[1]/2048;
      auto&E=C.E.at(e);auto&r=L.at(lifts[J.front()].pos-1);
      int q=l==3?4:l==6?3:5;auto&counts=report[l];
      auto b=allowed.try_emplace(E,E).first->second.allowed;
      System u;u.parity(O.at(id),E);u.known(r.p);
      if(!(b>>l&1)||!u.divisible(64)){counts[0]+=J.size();continue;}
      ++counts[1];
      assert(!(x[1]%2048));
      LocalLists A(u,l,mx);
      auto&g=bank.try_emplace(make_pair(l,E),E,l).first->second;
      vector<Plan>P;
      for(auto&plan:A.plans){
         int t=0;bool odd=false;
         for(auto&v:plan){
            t+=v[0]*v[2]*v[2];
            if((v[1]+v[2])%2)odd=true;
         }
         if(t==8&&!odd)continue;
         if(g.passes(plan)){
            for(auto&v:plan)assert((v[0]==2||v[0]==4)&&v[1]==1);
            P.push_back(plan);
         }
      }
      assert(!P.empty());
      map<F,vector<int>> refined;
      for(int j:J){
         auto&a=lifts[j];
         refined[bits(L.at(a.pos-1),a,q)].push_back(j);
      }
      counts[2]+=refined.size();
      for(auto&[sat,B]:refined){
         auto v=u;force(v,sat,q);
         Run S(P,v,l,mx);
         for(int j:B){
            auto&a=lifts[j];S.tests[Goal(l,L.at(a.pos-1),a)].first++;
         }
         S.check(v);
         for(int j:B){
            auto&a=lifts[j];int h=S.tests.at(Goal(l,L.at(a.pos-1),a)).second;
            ++counts[3+h];
            if(h!=2){keep[j]=0;counts[6]+=old[j]==2;}
         }
      }
   }
   cout<<"Partial "<<C.E.size()<<" "<<groups.size()<<endl;
   for(auto&[l,r]:report){
      cout<<"Companion "<<l;for(int x:r)cout<<" "<<x;cout<<endl;
   }
   ofstream o(dst,ios::binary),t(support,ios::binary);assert(o&&t);
   int n=0,alone=0;set<int> pos,ids;set<Basis>E;
   for(int j=0;j<int(lifts.size());j++){
      t.put(char(keep[j]));
      if(!keep[j])continue;
      ++n;alone+=old[j]==2;
      auto&a=lifts[j];a.write(o);
      auto&r=L.at(a.pos-1);
      pos.insert(a.pos);ids.insert(r.id);E.insert(r.E);
   }
   o.close();t.close();assert(o&&t);
   cout<<"Second "<<n<<" "<<alone<<" "<<pos.size()<<" "<<ids.size()<<" "<<E.size()<<endl;
}
}
#ifndef OCTMULTIPARTIAL_INCLUDE
int main(int argc,char**argv){
    assert(argc==6);partial120::run(argv[1],argv[2],argv[3],argv[4],argv[5]);
}
#endif
