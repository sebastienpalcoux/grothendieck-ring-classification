// Proper supports at dyadic valuation seven. C++17 with assertions.
// Optional arguments are the input and output projection record files.
#define OCTMULTIEDGE_INCLUDE
#include "octmultiedge.cc"

namespace section120 {
using namespace edge120;

// The tests on Lambda and beta, in addition to those at the edge.
struct Check {
   int allowed;
   explicit Check(const Basis&E):allowed(Tests(E).mask){
      if(!allowed)return;
      auto W=doubled(E);
      for(auto a:kernel(W,255))for(int h=1;h<8;h++){
         a=residue(a,32);auto u=act(h,a)-sign(4,h)*a;
         if(residue(u,4)!=F{})allowed=0;
         for(int l:{3,6,7}){
            F t{};
            for(int g=0;g<8;g++)if(sign(l^2,g)>0)
               t=t+sign(4,g)*act(g,u);
            if(residue(t,16)!=F{})allowed&=~(1<<l);
         }
      }
      if(!allowed)return;
      induction(W).each([&](F z){
         if(!six120::C.good(z,0,true))return false;
         z=residue(z,16);auto iz=power(z,95,16);
         for(int l:{3,6,7})if(allowed>>l&1){
            bool same=true;
            for(int h=1;h<8&&same;h++){
               auto f=times2(iz,act(h,z),16);
               for(int g=1;g<8;g++)if(sign(l^2,g)>0&&
                     residue(f-act(g,f),16)!=F{})same=false;
            }
            if(same)allowed&=~(1<<l);
         }
         return !allowed;
      });
   }
};

// Tag (s,a,b,h,n). For s=4 the image of the stabilizer is generated
// by h. For s=2 the two possible modes are 2 and h.
using Tag=array<int,5>;
using Plan=vector<Tag>;
int mask(Tag t){
   if(t[0]==1)return 4;
   if(t[0]==2)return 4|(1<<t[3]);
   int m=0;
   for(int j=1;j<8;j++)if(sign(t[3],j^2)>0)m|=1<<j;
   return m;
}
vector<int> reps(Tag t){
   if(t[0]==1)return {0};
   if(t[0]==2)return {0,lowbit(2^t[3])};
   vector<int> r;
   for(int g=0;g<8;g++)if(g<(g^t[3]))r.push_back(g);
   return r;
}
constexpr int width=35;
using Vec=array<uint8_t,2*width>;
int md(int i,int scale){return scale*(i%width>=7&&i%width<14?64:32);}
Vec add(Vec a,const Vec&b,int scale=1){
   for(int i=0;i<2*width;i++)a[i]=(a[i]+b[i])&(md(i,scale)-1);
   return a;
}
Vec neg(Vec a,int scale=1){
   for(int i=0;i<2*width;i++)a[i]=(-a[i])&(md(i,scale)-1);
   return a;
}
template<class Fn>Vec moments(Fn f,int scale=1){
   Vec r{};
   int k=0;
   auto take=[&](int i,int j){
      auto[a,b]=f(i,j);
      r[k]=a&(md(k,scale)-1);r[k+width]=b&(md(k,scale)-1);k++;
   };
   for(int i=1;i<8;i++)take(i,0);
   for(int i=1;i<8;i++)take(i,i);
   for(int i=1;i<8;i++)for(int j=1;j<i;j++)take(i,j);
   assert(k==width);return r;
}

// The local ratios, with chi_4(h) subtracted throughout.
Mat local_row(F x){
   Mat p{};
   for(int i=0;i<8;i++){
      Z w{};
      for(int k=0;k<4;k++){
         auto&r=D0[(i&4)+k];
         int z=inner_product(x.begin(),x.end(),r.begin(),0);
         assert(z%8==0);w=w+four120::root[k]*U(z/8);
      }
      p[i]=w.shift(i);
   }
   return p;
}
Vec local(Tag t,int l,Mat p,int scale=1){
   auto[s,a,b,h,n]=t;
   auto r=reps(t);
   for(auto&u:p)u=four120::Pair::shrink(u,n);
   Z d[8][8]{};
   for(int g:r){
      auto x=p[g].inv();
      for(int i=1;i<8;i++)d[i][g]=x*p[g^i]-four120::root[0]*sign(i,4);
      d[0][g]=four120::root[0];
   }
   return moments([&](int i,int j){
      Z z{};
      for(int g:r)z=z+d[i][g]*d[j][g]*U(a*(a+b*sign(l^2,g)));
      return make_pair(z.a,z.c);
   },scale);
}
struct Part{
   Tag t;
   Vec v;
   int x;
   bool operator<(const Part&p)const{return tie(t,x,v)<tie(p.t,p.x,p.v);}
};
using Coordinates=vector<pair<Tag,F>>;
struct Rows:System{
   Tag t;
   int l,mx;
   F x{},bounds{};
   set<Part>&parts;
   int scale;
   Coordinates* saved;
   Rows(const System&B,Tag t,int l,int y,set<Part>&p,bool several=true,
        int scale=1,Coordinates* saved=nullptr)
        :System(B),t(t),l(l),mx(y),parts(p),scale(scale),saved(saved){
      auto[s,a,b,h,n]=t;
      int q=l==3?4:l==6?3:5;
      for(int i=0;i<7;i++){
         if(!(mask(t)>>label[i]&1))for(int j=0;j<3;j++)vanish(i+7*j);
         bounds[i]=isqrt((i==6?4608:(i==2||(several&&i==q)?4096:8192))/s);
      }
      Row u{};u[q+14]=a;u[16]=U(-b);T.add(u);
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
      if(64*a%int(m/T.A[20][20])==0)rec(0);
   }
   void rec(int i){
      int s=t[0],a=t[1],b=t[2];
      if(i==7){
         auto p=local_row(x);int k=PS::sval(p[0]);
         if(k>=20||k!=PS::sval(p[4]))return;
         for(int u:{a+b,a-b})if(u&&k>=4*(4+ord2(abs(u))))return;
         t[4]=k;parts.insert({t,local(t,l,p,scale),x[2]});
         if(saved)saved->emplace_back(t,x);
         return;
      }
      auto&r=T.A[19-i];U y=U(-64*a)*r[20];
      for(int k=0;k<i;k++)y-=r[19-k]*U(x[k]);
      y&=m-1;
      int q=r[19-i];if(y%q)return;
      int d=m/q,lim=bounds[i],u=-lim+rem2(int(y/q)+lim,d);
      for(x[i]=u;x[i]<=lim;x[i]+=d){
         int z=x[i]-a*mx;
         if(i==2&&s*z*z>(8-s*a*a)*(512-2*mx*mx))continue;
         rec(i+1);
      }
   }
};

using Half=pair<int,Vec>;
struct Marks{
   int weight,norm;
   Plan plan;
   bool operator<(const Marks&r)const{
      return tie(weight,norm,plan)<tie(r.weight,r.norm,r.plan);
   }
};
struct LocalLists{
   int scale;
   vector<Part> L;
   map<Half,set<Marks>> halves;
   set<Plan> plans;
   void rec(int left,int j,Vec v,int x,Marks y){
      if(left==0){halves[{x,v}].insert(y);return;}
      for(int i=j;i<int(L.size());i++){
         auto&p=L[i];auto[s,a,b,h,n]=p.t;
         if(s*a*a>left)continue;
         auto z=y;z.weight+=s*b*b;if(z.weight>8)continue;
         z.norm+=s*p.x*p.x;if(z.norm>4096)continue;
         z.plan.push_back(p.t);
         rec(left-s*a*a,i,add(v,p.v,scale),x+s*a*p.x,z);
      }
   }
   LocalLists(const System&B,int l,int mx,bool several=true,int scale=1)
        :scale(scale){
      set<Part>P;
      for(int s:{1,2,4})for(int a=1;a<=2;a++)for(int b=0;b<=2;b++)
      for(int h=0;h<8;h++){
         if(s*a*a>4||s*b*b>8)continue;
         if(s==1&&(b||h))continue;
         if(s==2&&(!h||h==2||(b&&h!=l)))continue;
         if(s==4&&(!h||(b&&sign(h,2^l)<0)))continue;
         Rows group(B,{s,a,b,h,0},l,mx,P,several,scale);
      }
      L.assign(P.begin(),P.end());rec(4,0,{},0,{});
      for(auto&[h,A]:halves){
         Half k{8*mx-h.first,neg(h.second,scale)};if(k<h)continue;
         auto it=halves.find(k);if(it==halves.end())continue;
         for(auto&a:A)for(auto&b:it->second){
            if(a.weight+b.weight>8||a.norm+b.norm>4096-8*mx*mx)continue;
            Plan q=a.plan;q.insert(q.end(),b.plan.begin(),b.plan.end());
            sort(q.begin(),q.end());plans.insert(q);
         }
      }
   }
};
}

namespace section120 {
// The other seven ratios come from the induction labels.
// In the two coordinates keep the basis 1,sqrt(F), or 1,phi at F=5.
struct Entry{
   bool good=false,leading=false;
   F d[8]{};
   void init(const F&z,int r,int q){
      auto v16=residue(z,16);
      if(!six120::C.good(v16,r,false))return;
      auto p=profile(v16,r,false);assert(p);
      good=true;leading=leading2(p->first,p->second);
      auto inv=power(z,6*q-1,q);
      d[0]=::one;
      for(int h=1;h<8;h++){
         auto u=power(residue(half(prod(act(h,rho),invrho)),q),r,q);
         auto v=times2(times2(act(h,z),inv,q),u,q);
         d[h]=residue(v-sign(4,h)*::one,q);
      }
   }
   Vec values(Tag t,int l,int scale=1)const{
      int s=t[0],a=t[1],b=t[2];
      return moments([&](int i,int j){
         F z=radical(times2(d[i],d[j],scale*(i==j?64:32)));
         int x=z[0]*a*a,y=z[l==3?2:l==6?1:3]*a*b;
         int v=4/s;
         assert(!(x%v)&&!(y%v));x/=v;y/=v;
         if(l==6)x-=y,y*=2;
         return make_pair(x,y);
      },scale);
   }
};
const Entry& find_entry(F z,int n,int q){
   static F u4=half(prod(prod(rho,rho),prod(rho,rho)));
   static map<pair<int,F>,Entry> bank;
   z=normal(times2(power(residue(u4,q),n/4,q),residue(z,q),q),q);
   // Separate the lists at different precisions.
   auto[it,fresh]=bank.try_emplace(make_pair(n%4+q,z));
   if(fresh)it->second.init(z,n%4,q);
   return it->second;
}
using Data=map<Vec,bool>; // true if some choice supplies the coefficient at three
struct GlobalLists{
   Basis W;
   int l;
   map<Plan,Data> bank;
   int scale;
   GlobalLists(const Basis&E,int k,int scale=1):W(doubled(E)),l(k),scale(scale){}
   void one_tag(Data&R,Tag t){
      int s=t[0],a=t[1],n=t[4];
      if(s==1){
         if(n%4!=2)return;
         int d[8];d[0]=1;
         for(int i=1;i<8;i++)d[i]=sign(i,2)-sign(i,4);
         auto v=moments([&](int i,int j){return make_pair(a*a*d[i]*d[j],0);},scale);
         R[v]=true;return;
      }
      auto L=kernel(W,mask(t));
      for(int i=0;i<n;i++)cut(L);
      Slice S(L,n);
      for(int&u:S.v)u-=4*((s==2)+(scale==2));
      S.each([&](F z){
         auto&v=find_entry(z,n,scale*(s==4?16:32));
         if(v.good){
            auto&b=R[v.values(t,l,scale)];
            if(v.leading)b=true;
         }
         return false;
      });
   }
   const Data& get(Plan p){
      auto[it,fresh]=bank.try_emplace(p);
      auto&R=it->second;if(!fresh)return R;
      if(p.size()==1){one_tag(R,p.front());return R;}
      Tag t=p.back();p.pop_back();
      auto&u=get(p);auto&v=get({t});
      for(auto&[x,m]:u)for(auto&[y,n]:v){
         auto&b=R[add(x,y,scale)];if(m||n)b=true;
      }
      return R;
   }
   bool passes(Plan p){
      auto cost=[](Tag t){return t[0]*t[1]*t[1];};
      sort(p.begin(),p.end(),[&](Tag x,Tag y){
         if(cost(x)!=cost(y))return cost(x)<cost(y);
         return x<y;
      });
      Plan q;
      int v=0;while(v<4){
         v+=cost(p.back());q.push_back(p.back());p.pop_back();
      }
      assert(v==4);
      auto&u=get(p);auto&w=get(q);
      for(auto&[k,b]:u){
         auto it=w.find(neg(k,scale));
         if(it!=w.end()&&(b||it->second))return true;
      }
      return false;
   }
};

struct Reduction{
   const vector<Basis>&orders;
   Energy energy;
   map<Basis,Check> check;
   map<pair<int,Basis>,System> parity;
   map<array<int,17>,bool> real;
   map<pair<int,Basis>,GlobalLists> entries;
   map<tuple<int,Basis,F>,int> table;
   array<ll,3> weights[3]{};
   explicit Reduction(const vector<Basis>&orders):orders(orders){}
   int stage(const LowRecord&r){
      int l=other(r.p);
      if(!l||r.p[11]!=-D/2)return 0;
      auto c=check.try_emplace(r.E,r.E).first->second.allowed;
      if(!(c>>l&1))return 0;
      auto[t,add]=real.try_emplace(r.p);
      if(add)t->second=energy.proves(r.p,l);
      if(!t->second)return 0;
      F key{l,r.p[10],r.p[12]>0,r.p[13]>0,r.p[9]==D,
            ll(D)*((D+r.p[9])/2+r.p[8])==2LL*r.p[8]*r.p[8]};
      auto[q,newkey]=table.try_emplace(make_tuple(r.id,r.E,key));
      if(!newkey)return q->second;
      auto[it,fresh]=parity.try_emplace(make_pair(r.id,r.E));
      if(fresh)it->second.parity(orders.at(r.id),r.E);
      System u=it->second;u.known(r.p);
      if(!u.divisible(64))return 0;
      assert(r.p[10]%2048==0);
      LocalLists A(u,l,r.p[10]/2048);
      if(A.plans.empty())return q->second=1;
      auto&g=entries.try_emplace(make_pair(l,r.E),r.E,l).first->second;
      for(auto&p:A.plans)if(g.passes(p))return q->second=3;
      return q->second=2;
   }
};
vector<LowRecord> filter(const vector<LowRecord>&rows){
   auto O=basefour::orders(5,0);
   Reduction R(O);set<int> I;set<Basis> E;
   vector<LowRecord> out;ll count=0;
   for(auto&r:rows){
      int k=R.stage(r);
      int l=other(r.p);
      for(int i=0;i<k;i++)R.weights[i][l==3?0:l==6?1:2]+=r.ny;
      if(k==1||k==2)continue;
      I.insert(r.id);E.insert(r.E);count+=r.ny;
      out.push_back(r);
   }
   for(auto&a:R.weights)cout<<"Section "<<a[0]<<" "<<a[1]<<" "<<a[2]<<"\n";
   cout<<"After section "<<E.size()<<" "<<I.size()<<" "<<out.size()<<" "<<count<<endl;
   return out;
}
}
#ifndef OCTMULTISECTION_INCLUDE
int main(int argc,char**argv){
    using low120::LowRecord;
    using section120::filter;
    if(argc==1){
        low120::init();
        second120::normalizer=prod(global120::generators[4],global120::generators[4]);
        filter(edge120::filter(sparse120::filter(0,light120::filter(light120::make_rows(0)))));
    }else{
        assert(argc==3);
        prepare();six120::C.init();next120::cuts("octmultinext.txt");
        second120::normalizer=prod(global120::generators[4],global120::generators[4]);
        vector<LowRecord> rows;LowRecord r;
        ifstream f(argv[1]);assert(f);
        while(r.read(f))rows.push_back(r);
        assert(f.eof()&&rows.size()==38829);
        auto out=filter(rows);ofstream g(argv[2]);assert(g);
        for(auto&r:out)r.write(g);
        assert(g);
    }
}
#endif
