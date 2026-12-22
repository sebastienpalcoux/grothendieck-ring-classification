// Contact at three and primitive sixteenth roots. C++17 with assertions.
// Verify octmultifivecontact.txt using octmultifivecontactbound.py first.
#define OCTMULTIFIVEPAIR_INCLUDE
#include "octmultifivepair.cc"
namespace contact120{
using namespace pair120;
using pair120::Profile;
using pair120::Class;
using pair120::Probe;
// The additional linear bounds, verified separately over fractions.
struct ExtraBounds {
   map<Profile,array<int,8>> tests;
   ExtraBounds(){
      ifstream f("octmultifivecontact.txt");assert(f);
      string line;while(getline(f,line)){
         istringstream y(line);int k,n;Profile p{};assert(y>>k>>n);
         for(int& a:p)assert(y>>a);
         int i=0;if(k){i=1;while(i<=7&&conductor[i-1]!=k)++i;assert(i<=7);}
         tests[p][i]=k?n:1;
      }
   }
};

// Third-power residue after removing the radical at three, modulo
// scalar units and Galois, along with the parity of the valuation.
int code3(F a,int m){
   int t=65536;
   for(int g=0;g<8;g++){
      int n=0;
      for(int x:six120::normalodd(act(g,a),3))n=n*3+x;
      t=min(t,n);
   }
   assert(t>0&&t<65536);
   return 2*t+(m&1);
}
int sign_mask(int sig){
   for(int h=1;h<8;h++){
      bool good=true;
      for(int g=0;g<8;g++)if((((sig>>g)^sig)&1)!=(sign(h,g)<0))good=false;
      if(good)return 1<<h;
   }
   return 1;
}
struct Survey {
   // J_i,J_j,third-power code,signature bit.
   using Link=array<int,4>;
   using Stamp=array<F,7>;
   using Body=map<Stamp,set<Link>>;
   using Key=tuple<Basis,int,int,int,int,int>;
   map<Key,Body> cache;
   static int mask(const PS::Col& r){
      int pass=254;
      for(int g=0;g<8;g++){
         int h=0;
         for(int t=0;t<21;t++)if(r[t])h|=sign(g,label[t%7])<0?1:2;
         if(h==3)continue;
         for(int l=1;l<8;l++)if((sign(g,l)<0)==(h==2))pass&=~(1<<l);
      }
      return pass;
   }
   struct Maker {
      int i,j;
      vector<int> H;
      Maker(int i,int j):i(i),j(j){
         for(int h=0;h<8;h++)if(sign(label[i]^label[j],h)>0)H.push_back(h);
      }
      int trans(int mask)const{
         for(int h:H)for(int l=1;l<8;l++)
            if((mask>>l&1)&&sign(l^label[i],h)<0)return h;
         assert(false);return -1;
      }
      Stamp stamp(F z,int cat,int mask)const{
         Stamp s{};
         if(cat==2)return s;
         z=residue(z,16);
         F inv=power(z,95,16);
         int h0=cat==4?trans(mask):0;
         for(int h=1;h<8;h++){
            F v=times2(act(h,z),inv,16),r{};
            if(cat==4)r=v+act(h0,v);
            else{
               for(int g:H)r=r+act(g,v);
               if(!cat)r=8*v-r;
            }
            s[h-1]=residue(r,16);
         }
         return s;
      }
      void put(Body& out,F z,int cat,int mask,int code,int sg)const{
         auto v=radical(residue(z,16));
         auto& c=out[stamp(z,cat,mask)];
         for(int t=1;t<16;t+=2)c.insert({rem2(t*v[2+i],16),rem2(t*v[2+j],16),code,sg});
      }
      Body base(const Lattice& A,const vector<Class>& opts)const{
         Body b;
         for(auto& [m,w]:opts)if(A.contains(w)){
            using namespace six120;
            auto& t=C.masks[m];
            for(auto& [a,r]:C.H.at(pack4(normal(mul(w,t.inv,16),16))))
               put(b,w,0,0,code3(mododd(prod(a,t.a),3),m),0);
         }
         assert(!b.empty());return b;
      }
   };
   const Body& labels(const Lattice& A,const Maker& M,int cat,int n,int mask){
      Key key{A.a,M.i,M.j,cat,n,mask};auto it=cache.find(key);if(it!=cache.end())return it->second;
      assert(six120::bits(mask)>=2&&n>=0&&n<=2);
      Lattice H(64);for(auto& x:Restrict::dual(A))H.add((4<<n)*x);
      six120::Slice S(six120::kernel(H.a,mask),0);Body b;
      S.each([&](F z){
         using namespace six120;
         for(int m:C.coarse[pack3(z)]){
            auto& t=C.masks[m];int sig=t.sig;
            if(sig==0||sig==255)continue;
            int sk=sign_mask(sig);if(sk!=1&&!(sk&mask))continue;
            F w=normal(mul(residue(z,16),t.inv,16),16);
            auto it=C.H.find(pack4(w));if(it==C.H.end())continue;
            for(auto& [a,r]:it->second){
               F u=mododd(prod(a,t.a),3);
               if(!(m&1)&&tr(u)%3)continue;
               M.put(b,z,cat,mask,code3(u,m),sk);
            }
         }
         return false;
      });
      return cache.emplace(key,move(b)).first->second;
   }
};
struct Gate{
   Survey& T;
   Angles& A;
   const Lattice& R;
   const Spec& a;
   Survey::Maker M;
   Survey::Body beta;
   int i,j;
   bool contact;
   using Id=array<int,5>;
   map<Id,bool> tested;
   int failures[4]{};
   Gate(Survey& T,Angles& A,const Lattice& R,const Spec& a,const vector<Class>& opts,int i,int j,int c):
       T(T),A(A),R(R),a(a),M(i,j),beta(M.base(R,opts)),i(i),j(j),contact(c){if(c)assert(i==2);}
   bool possible(Id key){
      auto it=tested.find(key);if(it!=tested.end())return it->second;
      return tested.emplace(key,run(key)).first->second;
   }
   bool run(Id key){
      auto [cat,n,r,m,s]=key;
      auto& U=T.labels(R,M,cat,n,r);
      if(cat==8){
         for(auto& [t,B]:beta){
            auto it=U.find(t);if(it==U.end())continue;
            for(auto& z:B)for(auto& x:it->second){
               if(contact&&x[2]!=z[2])continue;
               if((z[0]-(x[0]<<n))%16||(z[1]-(x[1]<<n))%16)continue;
               if(!A.covers(a,x[3]))return true;
            }
         }
      }else{
         auto& W=T.labels(R,M,cat,m,s);
         for(auto& [t,B]:beta)for(auto& [v,X]:U){
            Survey::Stamp w{};
            if(cat==4)for(int h=0;h<7;h++)w[h]=residue(t[h]-v[h],16);
            auto it=W.find(w);if(it==W.end())continue;
            for(auto& z:B)for(auto& x:X){
               if(cat==2){
                  if(contact&&x[2]!=z[2])continue;
                  if(((x[0]<<n)-2*z[0])%(n?32:16)||(A.covers(a,x[3])&2))continue;
               }
               for(auto& y:it->second){
                  if(cat==2){
                     if(((y[1]<<m)-2*z[1])%(m?32:16)||(A.covers(a,y[3])&4))continue;
                  }else{
                     if(contact&&x[2]!=z[2]&&y[2]!=z[2])continue;
                     int d=n&&m?32:16;
                     if(((x[0]<<n)+(y[0]<<m)-2*z[0])%d||((x[1]<<n)+(y[1]<<m)-2*z[1])%d)continue;
                     if(A.covers(a,x[3]|y[3]))continue;
                  }
                  return true;
               }
            }
         }
      }
      return false;
   }
   static bool match(const PS::Col& x,const PS::Col& y){
      for(int s:{1,-1})for(int h=0;h<8;h++){
         bool ok=true;
         for(int l=0;l<21;l++)if(x[l]!=s*sign(label[l%7],h)*y[l]){ok=false;break;}
         if(ok)return true;
      }
      return false;
   }
   bool removes(Probe& Q){
      if(Q.ids.empty()||Q.ids.size()>2)return false;
      auto* x=&Q.pool[Q.ids.front()];auto* y=&Q.pool[Q.ids.back()];
      if(x->v%4||y->v%4||x->v>8||y->v>8)return false;
      if(Q.ids.size()==1){
         if(x->s!=8)return false;
         assert(abs(x->r[i])==32&&abs(x->r[j])==32);
         if(possible({8,x->v/4,254}))return false;
         failures[0]++;return true;
      }
      if(x->s==4&&y->s==4&&abs(x->r[i])==32&&abs(x->r[j])==32){
         assert(abs(y->r[i])==32&&abs(y->r[j])==32);
         if(match(x->r,y->r)&&possible({8,x->v/4,254}))return false;
         if(possible({4,x->v/4,T.mask(x->r),y->v/4,T.mask(y->r)}))return false;
         failures[1]++;return true;
      }
      if(x->s==2&&y->s==2){
         if(!x->r[i])swap(x,y);
         if(abs(x->r[i])!=64||abs(y->r[j])!=64)return false;
         assert(!x->r[j]&&!y->r[i]);
         if(possible({2,x->v/4,T.mask(x->r),y->v/4,T.mask(y->r)}))return false;
         failures[2]++;return true;
      }
      return false;
   }
};

struct Primitive {
   using Row=array<int,2>; // eight times v,w
   vector<Row> good;
   int den=0,pure_i=0,pure_j=0,mixed=0;
   Primitive(Space& S,const Basis& B,int i,int j){
       // At the chosen dyadic embedding, sqrt(3)/i=3c sqrt(5), 15 c^2=-1.
       F R[6]{};int c=1;while(rem2(1+15ll*c*c,1<<12))c+=4;
       R[2]=one;R[3]=2*phi-one;R[4]=(3*c)*R[3];R[5]=(15*c)*one;
       vector<F> tests;
       for(auto y:B){
           for(int k=0;k<6;k++){
              F a=radical(y);
              tests.push_back({a[2+i],a[2+j],32<<k});
              y=times2(y,y,2048);
           }
       }
       auto can=[&](int a,int b){
           for(int s:{1,-1}){
              if((a+s*b)%2)return false;
              for(auto& t:tests){
                  F z=(a*rem2(t[0],t[2]))*residue(R[i],t[2])+(s*b*rem2(t[1],t[2]))*residue(R[j],t[2]);
                  if(residue(z,t[2])!=F{})return false;
              }
           }
           Mat f{};
           for(int g=0;g<8;g++){
              int u=a*sign(label[i],g),v=b*sign(label[j],g);
              int p=(i<4?u:0)+(j<4?v:0),r=(i>=4?-u:0)+(j>=4?-v:0);
              Z z=root[1]*U((p+r)/2)+root[3]*U((r-p)/2);
              f[g]=z*S.S.q0[g];
           }
           if(!S.test(f)||S.S.apply(f,true))return false;
           return true;
       };
       for(int a=0;a<=8;a++)for(int b=0;b<=8;b++)if(a||b){
          int orbit=a&&b?2:1;
          if(a*a*orbit>64||b*b*orbit>64)continue;
          if(!can(a,b))continue;
          good.push_back({a,b});int d=8/gcd(8,gcd(a,b));den=max(den,d);
          if(!b)pure_i=max(pure_i,d);else if(!a)pure_j=max(pure_j,d);else mixed=max(mixed,d);
       }
   }
};

// Primitive phases for two modes of mass one half with Y_i=Y_j=0.
// A return value 1 gives an exclusion on the order, 2 excludes
// integral U_i,U_j, and 0 imposes no restriction.
int primitive(Space& S,const Basis& B,int i,int j,Odd& L,const array<int,8>& low){
   auto& a=S.S.a;
   if(a[off+Y12+i]||a[off+Y12+j])return 0;
   if(!((i==2&&(j==4||j==5))||(i==4&&j==5)))return 0;
   Primitive v(S,B,i,j);
   bool pair=false,half=true;
   for(auto p:v.good)if(p[0]&&p[1]){
      if(i==4&&p[0]==p[1])continue;
      pair=true;if(p[0]!=4||p[1]!=4)half=false;
   }
   Eql E=L.H;L.add(E,a);S.beta(E);assert(L.ok(E));
   if(!pair&&(i==4||j==4)&&low[5]>=666667){
      bool ok=(i==4?v.pure_i:v.pure_j)<=1;
      if(i==4&&v.den<=2&&low[5]>=980000&&low[6]>=980000)ok=true;
      if(ok){
          L.eq(E,{},6*radical_form(6),{},16);
          if(!L.ok(E))return 1;
      }
   }
   if(i==2&&j==5&&v.pure_i<=1&&v.pure_j<=1&&half&&low[3]>=600000&&low[6]>=750000){
      L.eq(E,{},6*radical_form(4),{},32);
      L.eq(E,{},30*radical_form(7),{},16);
      if(!L.ok(E))return pair?2:1;
   }
   return 0;
}

struct Extended:Probe{
   Gate& gate;bool require_fraction=false;
   Extended(PS& P,int i,int j,int angles,Gate& G):Probe(P,i,j,angles),gate(G){}
   void rec(int first,OrbitCost left,Bounds cap){
        if(++visited>limit)return;int l=left[0]?0:3;
        if(!left[l]){
           visit();
           if(sol&&require_fraction){
              bool integer=true;
              for(int h:ids)if(pool[h].r[i]%32||pool[h].r[j]%32)integer=false;
              if(integer){gate.failures[3]++;sol=0;cat=0;}
           }
           if(sol&&gate.removes(*this)){sol=0;cat=0;}
           return;
        }
        for(int h=first;h<int(pool.size());h++){
            auto& x=pool[h];
            if(!x.cost[l]||x.cost[0]>left[0]||x.cost[3]>left[3])continue;
            auto u=left;
            for(int k=0;k<6;k++)u[k]-=x.cost[k];
            if((!u[0]&&(u[1]||u[2]))||(!u[3]&&(u[4]||u[5])))continue;
            bool ok=true;auto v=cap;
            for(int k=0;k<28;k++)if((v[k]-=x.cap[k])<0){ok=false;break;}
            if(!ok)continue;
            ids.push_back(h);rec(h,u,v);ids.pop_back();
            if(sol||visited>=limit)return;
        }
   }
};
struct Work {
   ExtraBounds bounds;
   Survey survey;
   ll count[10]{},totals[4]{};
   set<Profile> pending;
   set<Basis> orders;
   bool exclude(const Basis& B,Odd& L,const Spec& a,Vac& V,const vector<Class>& opts,pair120::Work& P){
      count[0]++;
      int i=-1,j=-1,n=0;
      for(int r=0;r<6;r++){
         int b=a[off+A12+2*r+1];
         if(a[off+A12+2*r]+b!=D)return false;
         if(r>=2&&b){
            if(b!=D/2)return false;
            if(!n++)i=r;else j=r;
         }
      }
      if(n!=2||2*a[off+T]-a[off+Y5]!=D)return false;
      count[1]++;
      Stable H(a,0,V);Space S(4,H);assert(S.lambda()&&S.gamma());
      Restrict R(H,B);assert(!R.fail);
      auto& low=bounds.tests[profile(a)];
      int test=primitive(S,B,i,j,L,low);
      if(test==1){count[2]++;return true;}
      if(test==2)count[3]++;
      Gate G(survey,P.angles,R.A,a,opts,i,j,low[0]);
      int flags=P.angles.covers(a,P.signs.bits(R.A));
      PS X(a,4,0,S,B);
      int v=Active::val(X,i,j);
      Active A(X,i,j,1<<max(0,8-v/4));A.rec(20,0);
      if(A.calls>=A.stop||int(X.out.size())>=A.limit||
          (v>11&&X.out.size()>=2000)){count[4]++;return false;}
      Extended Q(X,i,j,flags,G);Q.require_fraction=test==2;Q.rec(0,Q.goal,Q.rem);
      if(Q.visited>=Q.limit){count[5]++;return false;}
      if(Q.sol){count[6]++;return false;}
      count[7]++;
      for(int t=0;t<4;t++)totals[t]+=G.failures[t];
      return true;
   }
   bool keep(const Basis& B,Odd& L,const Spec& a,Vac& V,const vector<Class>& opts,pair120::Work& P){
      if(exclude(B,L,a,V,opts,P))return false;
      pending.insert(profile(a));orders.insert(B);count[8]++;
      return true;
   }
   void report()const{
      cout<<"Contact filters";
      for(int t=0;t<9;t++)cout<<" "<<count[t];
      cout<<" profiles "<<pending.size()<<" orders "<<orders.size()<<endl;
      cout<<"Additional multiset exclusions";
      for(ll n:totals)cout<<" "<<n;
      cout<<endl;
   }
};
}
#ifndef OCTMULTIFIVECONTACT_INCLUDE
int main(){
    using namespace fivecase;
    prepare();six120::C.init();next120::cuts("octmultinext.txt");
    Coarse c(4,0);Filter F;
    plus120::Work W;pair120::Work P;contact120::Work T;
    for(auto& B:c.O){
        auto z=c.search(B);if(z.empty())continue;
        Odd L(4,0,B);
        for(auto& a:z){
            auto opts=F.pass(L,a);if(opts.empty())continue;
            F.orders.insert(B);
            if(!W.exclude(B,L,a,F.V)&&P.keep(B,a,F.V,opts))
               T.keep(B,L,a,F.V,opts,P);
        }
    }
    c.report();F.report();
    fiveunits::Trace().check(F.single);
    W.report();P.report();T.report();
}
#endif
