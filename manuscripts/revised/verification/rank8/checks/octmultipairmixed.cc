// Mixed coordinate powers on the two remaining integral supports.
// C++17 with assertions. Input: projection catalog, signed records and flags
// of octmultipairnine. Output: filtered records and flags.
#define OCTMULTIPAIRNINE_INCLUDE
#include "octmultipairnine.cc"
namespace full120{
using namespace nine120;
using pairwhole120::Tag;
using Obj=pair<Tag,F>;
using Xset=vector<Obj>;
using A4=array<F,8>;
using Lanes=array<uint8_t,16>;
using Maps=array<Lanes,8>;
using Vectors=array<uint8_t,97>;
// Fixed scalar linear forms. Each lane gives a necessary test.
struct Forms{
   array<Lanes,136> m{};
   Forms(){
      U q=1859;for(auto&line:m)for(auto&i:line){q=q*1664525u+1013904223u;i=q>>26;}
   }
   void add(Lanes& v,int row,const F&r)const{
      for(int k=0;k<8;k++)if(int h=r[k])for(int l=0;l<16;l++)v[l]+=m[row+k][l]*h;
   }
};
static const Forms forms{};
struct Rcu{
    int value,k;bool lead;
    A4 x;
    Maps global{},second{};
    Rcu(F z,int i,int s,int a,int n,int k,bool l):k(k),lead(l){
       value=(s*a*(1<<(n/4))*radical(z)[pairwhole120::at[i]])&127;
       auto iz=power(z,383,64);
       for(int g=0;g<8;g++)x[g]=residue(act(g,z),64);
       for(int h=1;h<8;h++){
          auto f=times2(iz,act(h,z),64)-::one;
          for(int g=0;g<8;g++){
             auto r=residue(act(g,f),32);
             forms.add(global[g],8*h,r);
             forms.add(second[g],72+8*h,r);
          }
       }
    }
};
// Residues modulo 64. Slot zero is the radical coefficient.
// Slots 1-16 give f,f^2, with f=p/c. The remaining blocks of
// 16 give coordinate products and linear forms.
struct Mix{
   Vectors t{};
   bool operator<(const Mix&b)const{return t<b.t;}
   Mix sub(const Mix&b)const{Mix a;for(int l=0;l<int(t.size());l++)a.t[l]=(t[l]-b.t[l])&63;return a;}
   Mix plus(const Mix&b)const{Mix a;for(int l=0;l<int(t.size());l++)a.t[l]=(t[l]+b.t[l])&63;return a;}
   Mix scale(int m)const{
      Mix a;
      for(int l=0;l<int(t.size());l++){
         int d=1;
         if(l<9||(l>=17&&l<33))d=m;
         else if(l<17||(l>=33&&l<49))d=m*m;
         a.t[l]=(t[l]*d)&63;
      }
      return a;
   }
};
// Bits indexed by c+3l+6r. The signature count c is capped at
// two, l records a leading term and r is the next radical bit.
// For a short group discard the extra bit. For a regular group
// check all seven bits, including the scaling.
using Ledger=map<Mix,unsigned>;
struct Terms{
   A4 inv;int m;array<int,8>w{};
   Maps local{};
   Terms(int i,int j,Tag t,const F&x,bool vac):m(vac?0:t[1]&255){
      auto C=local_row(x);int n=vac?0:t[2];
      assert(!(n%4));
      vector<int> e;
      if(vac||t[0]==8)e={0,1,2,3,4,5,6,7};
      else if(t[0]==2)e={0,2};
      else{
        int h=0;
        for(int t=1;t<8;t++){
           int v=0;for(int k=1;k<8;k++)if(sign(k^i,t)>0)v|=1<<k;
           if(v==m)h=t;
        }
        assert(h&&h!=2);
        int p=(h==1||h==3)?4:1;
        e={0,2,p,p+2};
      }
      for(int g:e){
         auto q=C[g].divide(n/4).inv();
         inv[g]=residue(four120::Space::cv(q),64);
         w[g]=vac?-(16*(g==0)+1+sign(i^j,g)):t[3]*(t[3]+t[4]*sign(g,i^j));
         for(int h=1;h<8;h++){
             auto z=C[g^h].divide(n/4)*q;
             auto r=residue(four120::Space::cv(z)-::one,32);
             forms.add(local[g],64+8*h,r);
         }
      }
   }
   Mix eval(const Rcu&u)const{
      Vectors m0{};
      m0[0]=u.value;
      for(int g=0;g<8;g++)if(int d=w[g]){
          F f=times2(inv[g],u.x[g],64);
          assert(bit(f)==1);
          auto S=times2(f,f,64);
          for(int k=0;k<8;k++)m0[1+k]+=2*d*f[k],m0[9+k]+=(d+32*(!m&&!g))*S[k];
          Lanes h{};forms.add(h,0,f);
          for(int k=0;k<16;k++){
             int a=u.global[g][k],b=local[g][k],c=u.second[g][k];
             m0[17+k]+=2*d*(a+b)*h[k];
             m0[33+k]+=2*d*h[k]*h[k^1];
             m0[49+k]+=2*d*a;
             m0[65+k]+=2*d*a*(b+c);
             m0[81+k]+=2*d*b;
          }
      }
      for(U k=0;k<m0.size();k++)m0[k]&=63;return Mix{m0};
   }
};
struct Engine{
   int i,j;
   Basis W;
   const pairwhole120::Global&base;
   using L=vector<Rcu>;
   map<Tag,L> pool;
   map<Obj,Ledger> memo;
   map<Xset,Ledger> both;
   Engine(int i,int j,const pairwhole120::Global&g):i(i),j(j),W(g.W),base(g){}
   const L& load(Tag t){
      auto[it,fresh]=pool.try_emplace(t);auto&v=it->second;if(!fresh)return v;
      auto [s,b,n,a,tr]=t;int m=b&255,d=b>>8;
      if(!s){
         induction(W).each([&](F z){z=residue(z,16);if(six120::C.good(z,0,true))v.emplace_back(z,i,8,1,0,0,false);return false;});
         return v;
      }
      auto R=kernel(W,m);for(int k=0;k<n;k++)cut(R);
      F h=power(residue(half(power(rho,4,32)),16),n/4,16);
      if(s==8){
         assert(m==254&&a==1&&!tr);
         Lattice Q(16);for(auto r:R)Q.add(times2(h,r,16));
         for(int v0=1;v0<=16;v0*=2){
           using A=pairwhole120::Universal;
           if(!base.target.count(A::value(v0*(1<<(n/4)))))continue;
           auto p=base.A.ids.find({i,d,v0});if(p==base.A.ids.end())continue;
           for(int id:p->second){
              auto&w=base.A.pool[id];
              if(Q.contains(w.z))v.emplace_back(w.z,i,s,a,n,w.k,true);
           }
         }
         return v;
      }
      assert(s==4||s==2);if(s==2)assert(m==((1<<i)|16)&&n>=4);
      Slice Q(R,n);
      Q.each([&](F z){
         auto y=times2(h,residue(z,16),16);
         if(bit(y)!=d||!invariant(y)||!six120::C.good(y,0,false))return false;
         auto p=second120::profile(y,0,false);assert(p);
         int u=signature(p->first);bool lead=i==2?leading2(p->first,p->second):i==3?!(p->first&2):true;
         v.emplace_back(y,i,s,a,n,u,lead);return false;
      });
      return v;
   }
   const Ledger& list(Obj r){
      auto[it,fresh]=memo.try_emplace(r);auto&A=it->second;if(!fresh)return A;
      auto[t,x]=r;bool vac=!t[0];Terms T(i,j,t,x,vac);
      for(auto&z:load(t)){
         auto q=T.eval(z);
         unsigned h=!z.k?3u:z.k==i?2u:1u;
         if(vac)h=1;
         for(int a=1;a<=(vac?1:15);a+=2){
            unsigned c=h<<(z.lead?3:0);
            if(!vac&&t[0]<8)c|=c<<6;
            else if((a*z.value)&64)c<<=6;
            A[q.scale(a)]|=c;
         }
      }
      return A;
   }
   static unsigned join(unsigned a,unsigned b){
      unsigned out=0;
      for(U j=0;j<12;j++)if((a>>j)&1)for(U k=0;k<12;k++)if((b>>k)&1){
         U cnt=min(2u,j%3+k%3),lead=((j/3)|(k/3))&1,even=(j/6)^(k/6);
         out|=1u<<(cnt+3*lead+6*even);
      }
      return out;
   }
   const Ledger& halves(const Xset&x){
      static const Ledger empty={{Mix{},1}};if(x.empty())return empty;
      if(x.size()==1)return list(x[0]);assert(x.size()==2);
      auto[it,fresh]=both.try_emplace(x);auto&R=it->second;
      if(fresh){
        auto&A=list(x[0]);auto&B=list(x[1]);
        for(auto&[a,t]:A)for(auto&[b,u]:B)R[a.plus(b)]|=join(t,u);
      }
      return R;
   }
   bool possible(const Xset&x,const Xset&y,const Ledger&goal){
      auto&A=halves(x);auto&B=halves(y);
      for(auto&[b,w]:B)for(auto&[h,d]:goal){
          auto it=A.find(h.sub(b));if(it==A.end())continue;
          auto v=join(it->second,w);
          // Leading term, count zero or at least two, matching radical bit.
          unsigned valid=(d&1?40u:0u)|(d&64?40u<<6:0u);
          if(v&valid)return true;
      }
      return false;
   }
};
struct PlanMix{
   using Q=pairwhole120::Quick;
   using P=pairwhole120::Tags;
   vector<pair<Xset,Xset>> opts;
   int r;
   PlanMix(const Q&v,int x,const set<P>&ps,const Matrix&M):r(v.k){
      for(auto&o:v.R){
         auto [s,m,n,a,b]=o.t;
         if(s*a*a==8&&ps.count({o.t})&&o.h==pairwhole120::Key{}&&a*s*o.x[r]==8*x)
             opts.push_back({Xset{{o.t,o.x}},Xset{}});
      }
      for(auto&[t,h]:v.med){
         Q::Small k{-t.h,8*x-t.d};if(k<t)continue;
         auto it=v.med.find(k);if(it==v.med.end())continue;
         for(auto&a:h)for(auto&b:it->second){
            P z;for(auto&u:a.items)z.push_back(u.t);for(auto&u:b.items)z.push_back(u.t);sort(z.begin(),z.end());
            if(!ps.count(z))continue;
            bool ok=true;for(int j=0;j<7;j++)if(a.sq[j]+b.sq[j]>M[j].xx)ok=false;
            if(!ok)continue;
            Xset s,w;for(auto&u:a.items)s.emplace_back(u.t,u.x);
            for(auto&u:b.items)w.emplace_back(u.t,u.x);
            opts.emplace_back(s,w);
         }
      }
   }
};
struct State{
   int b;Signed a;int id;
};
int shape(const Xset& p,const Xset& q){
    if(p[0].first[0]==8)return 1;
    if(p[0].first[0]==4&&!q.empty()&&q[0].first[0]==4)return 2;
    return 4;
}
void runM(char**argv){
 pairsieve120::init();auto L=catalog(argv[1]);auto O=basefour::orders(5,0);
 ifstream f(argv[2],ios::binary),g(argv[3],ios::binary);
 ofstream dst(argv[4],ios::binary),fl(argv[5],ios::binary);
 assert(f&&g&&dst&&fl);
 vector<Signed> src;
 vector<int> out;
 Signed a;Clip c;
 map<F,vector<State>>H;
 int id=0;
 while(a.read(f)){
    int b=g.get();int k=id++;assert(b>0&&b<=64);src.push_back(a);out.push_back(b);if(b==64)continue;
    auto&r=L.at(a.pos-1);int h=pairmask(r);assert(h==3||h==10);
    int e=c.tighten(r,a,other_label(h));H[F{h,e,a.pos}].push_back({b,a,k});
 }
 assert(id==24518&&f.eof()&&g.get()==-1);
 pairwhole120::Universal A;
 map<int,int> cnt;
 int w=0;int last=-1;
 map<F,pairwhole120::Global> bank;
 map<F,Engine> engines;
 for(auto&[k,v]:H){
    auto&r=L.at(k[2]-1);int h=pairmask(r);Grid G(h,r,O.at(r.id),c.E[k[1]]);
    if(last!=k[1]){engines.clear();last=k[1];}
    map<pairwhole120::Indices,array<PlanMix,2>> saved;
    for(auto&st:v){
       int b=st.b;auto&a=st.a;auto M=matrix(r,a);
       pairwhole120::Indices key(G,M,a);
       auto it=saved.find(key);
       if(it==saved.end()){
          auto&I=bank.try_emplace(F{k[1],G.i,G.j},G.i,G.j,c.E[k[1]],A).first->second;
          auto&T=bank.try_emplace(F{k[1],G.j,G.i},G.j,G.i,c.E[k[1]],A).first->second;
          pairwhole120::Joint R(G,M,a,I,T);assert(R.result==b);
          array<PlanMix,2> Q{PlanMix(R.I,a.xy[G.k],R.left,M),PlanMix(R.J,a.xy[G.l],R.right,M)};
          it=saved.emplace(key,move(Q)).first;
       }
       int y=0;
       for(int e=0;e<2;e++){
          auto&Q=it->second[e];int i=e?G.j:G.i,j=e?G.i:G.j;
          auto&B=engines.try_emplace(F{k[1],i,j},i,j,bank.at(F{k[1],i,j})).first->second;
          auto&goal=B.list({{},column(r,a)});
          assert(bool(b&(7<<(3*e)))==!Q.opts.empty());
          for(auto&[p,q]:Q.opts){
             int mark=shape(p,q)<<(3*e);
             if(!(y&mark)&&B.possible(p,q,goal))y|=mark;
          }
       }
       ++w;assert(!(y&~b));
       out[st.id]=((y&7)&&(y>>3))?y:0;
       if(out[st.id])cnt[h]++;
    }
 }
 cout<<"Supports "<<w<<" "<<cnt[3]<<" "<<cnt[10]<<endl;
 set<int> P,I;set<Basis>E;int keep=0;
 for(int k=0;k<id;k++)if(out[k]){
    auto&u=src[k];auto&r=L.at(u.pos-1);
    P.insert(u.pos);E.insert(r.E);I.insert(r.id);
    u.write(dst);fl.put(char(out[k]));keep++;
 }
 dst.close();fl.close();assert(dst&&fl);
 cout<<"Left "<<keep<<" "<<P.size()<<" "<<I.size()<<" "<<E.size()<<endl;
}
}
#ifndef OCTMULTIPAIRMIXED_INCLUDE
int main(int argc,char**argv){
   assert(argc==6);
   full120::runM(argv);
}
#endif
