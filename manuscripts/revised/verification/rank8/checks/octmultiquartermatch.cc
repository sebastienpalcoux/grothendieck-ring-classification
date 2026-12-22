// Denominator-four match at conductor 120. C++17 with assertions.
// Arguments: projection list, quarterframe records, output shape masks.
#define OCTMULTIQUARTERFOUR_INCLUDE
#include "octmultiquarterfour.cc"
namespace quartermatch120 {
using namespace twins120;
using twins120::Datum;
using twins120::Traits;
using twins120::sig;
using twins120::eps;
using quarterfour120::Grid;
using quarterfour120::cl;
using quarterprop120::Source;

// Four linear combinations modulo 128, followed by the four mixed
// products modulo 512. A collision can only keep extra candidates.

using L=uint64_t;
struct K2{
  static constexpr L M=0x007f007f007f007full;
  L h{};
  static constexpr L mask=0x01ff01ff01ff01ffull;
  L y{};
  K2 operator+(K2 k)const{return {(h+k.h)&M,(y+k.y)&mask};}
  K2 operator-(K2 k)const{return {(h+0x0080008000800080ull-k.h)&M,(y+0x0200020002000200ull-k.y)&mask};}
  bool operator<(K2 k)const{return tie(h,y)<tie(k.h,k.y);}
  bool operator==(K2 k)const{return h==k.h&&y==k.y;}
  static L weight(int i){L q=(i+1234)*0x65bac98e43520af1ull;return ((q^(q>>27))*0xc1a34b25687de0c9ull)&M;}
  void add(int i,int a){h=(h+(a&127)*weight(i))&M;}
  void z(int i,int x){y=(y+(L(x&511)<<(16*i)))&mask;}
  void point(int j,const Mat&C,int g,int w){
     if(!w)return;int i=128*j;
     auto a=C[g].inv();
     for(int k=1;k<8;k++){
        auto b=C[g^k]*a-Z{U(sign(4,k))};
        for(U v:{b.a,b.b,b.c,b.d})add(i++,2*w*int(v&127));
        auto c=b*b;
        for(U v:{c.a,c.b,c.c,c.d})add(i++,w*int(v&127));
        L l=(b.a+b.c)&127,d=(b.b+b.d)&127;add(i++,w*int(l*l));add(i++,w*int(d*d));add(i++,2*w*int(l*d));
     }
  }
  void signs(const Traits&t){
     for(int i=0;i<4;i++)z(i,t.X[i+2]);
     for(int g=0;g<8;g++)for(int j=0;j<4;j++)for(int k=j;k<4;k++){
         auto q=[&](int i){return 2*int((g&5)==eps(i))+4*int(g==eps(i));};
         point(4*j+k,t.C,g,-q(j)*q(k));
     }
  }
  void cell(const Datum&d){
     int q=0;
     for(int i=2;i<6;i++)if(d.t[i]){
        assert(d.t[i]*d.s==8);
        z(i-2,d.x[i]);q=label[i];
     }
     auto C=local_row(d.x);for(auto&v:C)v=v.divide(d.n/4);
     int seen=0,s=0;
     for(int g=0;g<8;g++)if(!(seen>>g&1)){
        ++s;
        for(int h=0;h<8;h++){
            bool ok=true;
            for(int k=1;k<8;k++)if((d.mask>>k&1)&&sign(k^q,h)<0)ok=false;
            if(ok)seen|=1<<(g^h);
        }
        int v[4]={};
        for(int j=0;j<4;j++){
           for(int k=2;k<6;k++)v[j]+=d.t[k]*sign(label[k],g^eps(j));
           assert(v[j]%2==0);v[j]/=2;
        }
        for(int j=0;j<4;j++)if(v[j])for(int k=j;k<4;k++)
            point(4*j+k,C,g,v[j]*v[k]);
     }
     assert(s==d.s);
  }
};
struct W2 {
 const Traits&t;
 vector<vector<const Datum*>> Q;
 vector<K2>A;
 array<map<K2,int>,16>M;
 array<vector<int>,16>B;
 int n=0;
 void raw(const Datum&d){
     assert(d.s==8||d.s==4);int m=0,k=0;
     for(int i=2;i<6;i++)if(d.t[i]){assert(d.s*d.t[i]==8);m|=1<<(i-2);k++;}
     assert(k==d.s/2);
     K2 a;a.cell(d);
     auto[it,b]=M[m].try_emplace(a,A.size());
     if(b){B[m].push_back(A.size());A.push_back(a);Q.emplace_back();}
     Q[it->second].push_back(&d);n++;
 }
 vector<array<int,3>> valid;
 K2 dest{};
 W2(const Traits&t,const Grid&G):t(t){
    dest.signs(t);
    for(auto&d:G.Q)raw(d);
 }
 void search(int a,int b,int c){
    if(B[c].empty()||B[a].empty()||B[b].empty())return;
    for(int i:B[a])for(int j:B[b]){
       if(a==b&&j<i)continue;
       auto it=M[c].find(dest-A[i]-A[j]);
       if(it!=M[c].end()&&(b!=c||it->second>=j))valid.push_back({i,j,it->second});
    }
 }
 void run(){search(15,15,15);for(int a=1;a<8;a++)if(__builtin_popcount(a)==2)search(a,15-a,15);}
};

// Classes of sqrt(5)*alpha/2^(n/4) up to an odd scalar. Retain
// even coordinates modulo eight, odd ones modulo sixteen.
struct Alpha{
   F z{};
   int sig;
   bool operator<(const Alpha&r)const{return tie(z,sig)<tie(r.z,r.sig);}
};
struct EList{
   Basis E;
   map<pair<int,int>,vector<Alpha>> M;
   EList(const Basis&E):E(E){}
   const vector<Alpha>&get(int m,int n){
     auto[it,f]=M.try_emplace(make_pair(m,n));auto&L=it->second;if(!f)return L;
     set<Alpha>S;
     F base=times2(power(residue(half(power(rho,4,32)),16),n/4,16),2*phi-::one,16);
     Basis W=doubled(E);
     auto add=[&](F z){
         z=residue(z,16);if(!six120::C.good(z,n,!m))return false;
         auto p=second120::profile(z,n,!m);assert(p);
         auto y=times2(z,base,16);
         for(int g:{1,2,4})if(cl(act(g,y)-y))return false;
         for(int j=0;j<8;j+=2)y[j]%=8;
         int b=0;
         if(m){
            if(!n)assert(p->first==1||p->first==3);
            int k=sig(p->first,n);assert(k);
            if(!n)assert(k==1||k==5);
            b=(k&2)?1<<k:0;
         }
         if(!(p->first&1)){
            auto d=mododd(radical(p->second),3);
            int h=!d[4]?(d[5]?2:0):!d[5]?1:d[4]==d[5]?3:4;
            b|=256*h;
         }
         if(!m)assert(b==256&&!p->first);
         S.insert({min(y,residue((-1)*y,16)),b});
         return false;
     };
     if(!m)induction(W).each(add);else{
       auto L=kernel(W,m);for(int j=0;j<n;j++)cut(L);Slice(L,n).each(add);
     }
     L.assign(S.begin(),S.end());return L;
   }
};
struct PTag{
   int m,n,h;
   auto key()const{return tie(m,n,h);}
   bool operator<(const PTag&t)const{return key()<t.key();}
   static int value(F u){int c=0;for(auto x:times2(u,power(rho,2,4),4))c=c*4+x;return c;}
   static PTag make(const Mat&C,int m,int n){return{m,n,value(four120::Space::cv(C[0].divide(n/4)))};}
   static PTag make(const Datum&d){return make(local_row(d.x),d.mask,d.n);}
};
struct RKey{
   int fs,z;
   bool operator<(const RKey&o)const{return tie(fs,z)<tie(o.fs,o.z);}
   RKey operator-(const RKey&o)const{return {fs^o.fs,(z+0x10101010-o.z)&0x0f0f0f0f};}
};
struct GR{
    EList R;
    GR(const Basis&E):R(E){}
    using CK=std::array<PTag,3>;
    map<PTag,map<RKey,int>> M;
    map<PTag,map<CK,bool>> B;
    const map<RKey,int>& get(PTag d){
        auto[it,f]=M.try_emplace(d);auto&V=it->second;if(!f)return V;
        for(auto&o:R.get(d.m,d.n)){
           F z=o.z;if(PTag::value(z)!=d.h)z=(-1)*z;
           if(PTag::value(z)!=d.h)continue;
           for(int u=1;u<16;u+=4){
              int c=0;for(int t=1;t<8;t+=2)c=c*256+((z[t]*u*(1<<d.n/4))&15);
              auto&L=V[{o.sig&255,c}];L|=1<<(o.sig>>8);
           }
        }
        return V;
    }
    bool solve(PTag I,CK q){
       sort(q.begin(),q.end());
       auto[it,f]=B[I].try_emplace(q,false);if(!f)return it->second;
       auto&V=get(I);auto&a=get(q[0]),&b=get(q[1]),&c=get(q[2]);
       if(V.empty()||a.empty()||b.empty()||c.empty())return false;
       for(auto&[u,x]:V)for(auto&[i,y]:a)for(auto&[j,z]:b){
           auto p=c.find(u-i-j);if(p==c.end())continue;
           int v=p->second,U=(y|z|v)&~1;
           if((U&2)||(__builtin_popcount(U)>1&&int(y>1)+int(z>1)+int(v>1)>=2))return it->second=true;

       }
       return false;
    }
};
struct Fast{
   const W2&H;GR&R;
   PTag I;
   struct X{
      Datum d;PTag tag;
   };
   vector<vector<X>>P;
   Fast(const W2&H,GR&R):H(H),R(R),I(PTag::make(H.t.C,0,0)){
       for(auto&K:H.Q){
          P.emplace_back();
          for(auto d:K){
             auto v=PTag::make(*d);
             if(!R.get(v).empty())P.back().push_back({*d,v});
          }
       }
   }
   using Q=std::array<int,4>;map<Q,ll> h;
   bool gram(const Datum&a,const Datum&b,const Datum&c){
       for(int i=0;i<7;i++)if(a.s*a.x[i]*a.x[i]+b.s*b.x[i]*b.x[i]+c.s*c.x[i]*c.x[i]>H.t.xn[i])return false;
       return true;
   }
   template<class Check>
   void run(Check check){
      for(auto [i,j,k]:H.valid){
        for(auto&a:P[i])for(auto&b:P[j])for(auto&c:P[k]){
           if(a.d.n&&b.d.n&&c.d.n)continue; if(!gram(a.d,b.d,c.d))continue;
           if(!R.solve(I,{a.tag,b.tag,c.tag}))continue;
           if(!check(a.d,b.d,c.d))continue;
           Q q{a.d.s,a.d.n,b.d.n,c.d.n};
           if(q[0]==8)sort(q.begin()+1,q.end());
           else if(q[1]>q[2])swap(q[1],q[2]);
           h[q]++;
        }
      }
   }
};

constexpr int num=7;
static constexpr Fast::Q tags[num]={
   {8,0,0,4},{8,0,4,4},{8,0,4,8},{8,0,8,8},
   {4,0,0,4},{4,0,4,4},{4,0,8,4}
};
void run(const char*prefix,const char*src,const char*dest){
   Source A(prefix,src);
   map<int,GR> pools;
   set<int> orders,projections;
   ofstream out(dest,ios::binary);assert(out);
   F counts{};array<ll,num> triples{};
   for(int j=0;j<int(A.A.size());j++){
      auto&a=A.A[j];auto&r=A.L.at(a.pos-1);
      unsigned char bits=0;
      if(mass(r)[5]==8){
         int e=A.index(j,2);
         auto[it,f]=pools.try_emplace(e,A.R.E[e]);
         Traits t(r,a,2);
         Grid G(t,A.system(e,j));
         W2 H(t,G);H.run();
         Fast z(H,it->second);
         z.run([](const Datum&,const Datum&,const Datum&){return true;});
         for(auto&[q,n]:z.h){
            int b=0;while(b<num&&tags[b]!=q)b++;
            assert(b<num);bits|=1<<b;counts[b]++;triples[b]+=n;
         }
         if(bits){
            ++counts[7];
            orders.insert(r.id);projections.insert(a.pos);
         }
      }
      out.put(char(bits));
   }
   out.close();assert(out);
   for(int i=0;i<num;i++){
      cout<<"Shape";
      for(auto k:tags[i])cout<<" "<<k;
      cout<<" "<<counts[i]<<" "<<triples[i]<<endl;
   }
   cout<<"Denominator four "<<counts[7]<<" "<<projections.size()
       <<" "<<orders.size()<<endl;
}
}
#ifndef OCTMULTIQUARTERMATCH_INCLUDE
int main(int argc,char**argv){
   assert(argc==4);
   quartermatch120::run(argv[1],argv[2],argv[3]);
}
#endif
