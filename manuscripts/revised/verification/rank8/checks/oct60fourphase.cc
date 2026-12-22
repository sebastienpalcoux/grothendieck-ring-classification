// Exact phase lists at conductor sixty. Input as in oct60twosupport.
#define OCT60_FOURTH_EXTRA
#include "oct60fourth.cc"
#include <unordered_map>
namespace fourphase1791 {
using namespace gg;
using namespace res1670;
using Phases=span1791::Phases;
namespace ts=twosupport1791;
using Row=ts::R;
using Data=map<const Orbit*,Key>;

RowV raw(const Key&v){return RowV(v.x,v.x+Nsig);}
Key key(const RowV&v){
   Key z;
   for(int j=0;j<Nsig;j++)z.x[j]=v[j]&(MODL-1);
   return z;
}
struct Span: Lattice{
   Span():Lattice(Nsig){}
   void add(Key v){test(raw(v));}
   void include(const Span&b){
      for(int i:b.p){
         for(int j=0;j<i;j++)assert(!(b.x[i][j]&(MODL-1)));
         test(b.x[i]);
      }
   }
   Key red(Key k)const{
      for(int j=0;j<Nsig;j++){
         k.x[j]&=MODL-1;
         if(x[j].empty()||k.x[j]<x[j][j])continue;
         int a=k.x[j]/x[j][j];
         for(int i=j;i<Nsig;i++)k.x[i]=Word(k.x[i]-a*x[j][i]);
      }
      return k;
   }
};
struct Moments{
   Key y;
   Data keys;
   Moments(const Regular&w,Phases&p,int degree){
      RowV u=moment(indrows(w),w,true,degree);
      Lattice L(u.size());
      L.test(u);
      map<const Orbit*,RowV> all;
      for(auto&f:p)for(auto o:f.rows)if(!all.count(o)){
         auto v=moment(o->rows,w,false,degree);
         L.test(v);all.emplace(o,move(v));
      }
      auto get=[&](const RowV&v){
         Key a{};
         for(int j=0;j<min(Nsig,int(L.p.size()));j++)
             a.x[j]=v[L.p[j]]&(MODL-1);
         return a;
      };
      y=Key{}-get(u);
      for(auto&[o,v]:all)keys[o]=get(v);
   }
   // Divide out the affine spans of the primitive phases.
   void project(const Span&L){
      vector<Key> a;
      for(int j:L.p)a.push_back(key(L.x[j]));
      for(;;){
         int best=MODL,i=-1,j=-1;
         for(int h=0;h<int(a.size());h++)for(int k=0;k<Nsig;k++){
            int v=a[h].x[k],d=v&-v;
            if(d&&d<best)best=d,i=h,j=k;
         }
         if(i<0)return;
         Key r=a[i];
         int m=rem(invodd(r.x[j]/best),MODL);
         for(auto&t:r.x)t=(t/best*m)&(MODL-1);
         assert(r.x[j]==1);
         auto apply=[&](Key&v){
            int t=v.x[j];
            for(int k=0;k<Nsig;k++)
               v.x[k]=(v.x[k]-t*r.x[k])&(MODL-1);
            v.x[j]=t*(MODL/best)&(MODL-1);
         };
         for(auto&v:a)apply(v);
         assert(a[i]==Key{});
         apply(y);
         for(auto&[o,v]:keys)apply(v);
      }
   }
};
struct Extra{
  D5 cap;
  Key k;
};
vector<Extra> columns(const Z&z,const Regular&w,Phases&p,const Moments& O){
    vector<Extra> out;
    if(z[T+2]!=P/2||z[T+3]!=P||z[T+4]!=P/2)return {{p[0].cost,Key{}}};
    assert(!z[N+2]&&z[N+3]==-P&&!z[N+4]);
    auto canonical=[](Row r){
       r[8]=r[9]=0;auto x=r;
       for(int i=0;i<8;i++)x=min(x,ts::change(r,i,1));return x;
    };
    map<Row,const Orbit*> ids;
    for(auto q:p[0].rows)ids[canonical(ts::row(q->rows[0],0,0))]=q;
    assert(ids.size()==p[0].rows.size());
    ts::Basic b(w,z,1);
    set<vector<Row>> cache;
    b.gen(p[0].rows,[&](const ts::Pack&r){
        if(b.test(r))return;
        vector<Row> R;
        map<Row,int>f;
        for(auto x:r.cells){
           auto a=canonical(x);
           if(++f[a]==int(ids.at(a)->rows.size())){f[a]=0;R.push_back(a);}
        }
        for(auto& [a,t]:f)assert(!t);
        sort(R.begin(),R.end());
        if(!cache.insert(R).second)return;
        Extra u{p[0].cost,Key{}};
        for(auto x:R){
           auto o=ids.at(x);
           u.cap=minus5(u.cap,o->cost);
           u.k=u.k+O.keys.at(o);
        }
        out.push_back(u);
    });
    return out;
}
// Each path is a choice of orbits. The state is the budget left.
// The edge labels sum to the difference from a fixed choice at the root.
struct Edge{int child;Key k;};
struct Node{
   Key r{};
   vector<Edge> links;
   void append(int j,Key x,const vector<Node>&t,Span&L){
      Key s=t[j].r+x;
      if(links.empty())r=s;
      else L.add(s-r);
      links.push_back({j,s-r});
   }
};
struct Graph{
   Span l;
   vector<Node> t;
   int root=-1;
   Key r()const{return t.at(root).r;}
   bool init(const Shell&s,const Moments&O,const vector<Extra>&extra={}){
      vector<Available> rows[5];
      for(auto p:s.rows)for(int i=0;i<5;i++)if(p->cost[i])
         rows[i].push_back({p->cost,O.keys.at(p)});
      map<D5,int> ids;
      auto visit=[&](auto&&self,const D5&cap)->int{
         auto [it,first]=ids.emplace(cap,-1);
         if(!first)return it->second;
         int j=-1;
         for(int i=0;i<5;i++)if(cap[i]&&(j<0||rows[i].size()<rows[j].size()))j=i;
         Node r;
         if(j>=0){
            for(auto&u:rows[j])if(below(u.cost,cap)){
               int a=self(self,minus5(cap,u.cost));
               if(a>=0)r.append(a,u.q,t,l);
            }
            if(r.links.empty())return -1;
         }
         it->second=t.size();t.push_back(move(r));return it->second;
      };
      if(s.type!=0)root=visit(visit,s.cost);
      else{
         Node a;
         for(auto&u:extra){
            int j=visit(visit,u.cap);if(j>=0)a.append(j,u.k,t,l);
         }
         if(a.links.empty())return false;
         root=t.size();t.push_back(move(a));
      }
      return root>=0;
   }
};
// Quotient by the other three affine spans and retain exactly
// the paths with the required residue in this quotient.
bool restrict(Graph&G,const Span&L,Key&y){
   auto target=L.red(y);
   bool fixed=true;
   for(int i:G.l.p)if(!(L.red(key(G.l.x[i]))==Key{})){fixed=false;break;}
   if(fixed)return target==Key{};
   vector<Set> opts(G.t.size());
   for(int i=0;i<int(G.t.size());i++){
      Set&u=opts[i];
      auto&edges=G.t[i].links;
      if(edges.empty())u.insert(Key{});
      for(auto&e:edges){
         auto&v=opts[e.child];
         if(i==G.root){
            if(v.count(L.red(target-e.k)))u.insert(target);
         }else for(auto&k:v)u.insert(L.red(k+e.k));
      }
   }
   if(!opts[G.root].count(target))return false;
   Graph T;
   vector<unordered_map<Key,int,Hash>> memo(G.t.size());
   auto rec=[&](auto&&self,int k,const Key&v)->int{
      auto [it,fresh]=memo[k].emplace(v,-1);
      if(!fresh)return it->second;
      Node t;
      auto&edges=G.t[k].links;
      if(edges.empty())assert(v==Key{});
      for(auto&e:edges){
         Key r=L.red(v-e.k);
         if(!opts[e.child].count(r))continue;
         int j=self(self,e.child,r);
         t.append(j,e.k,T.t,T.l);
      }
      assert(edges.empty()||!t.links.empty());
      it->second=T.t.size();T.t.push_back(move(t));return it->second;
   };
   T.root=rec(rec,G.root,target);
   y=y-T.r();G=move(T);
   return true;
}
Set values(const Graph&G){
   vector<Set> mem(G.t.size());
   vector<int> left(G.t.size());
   for(auto&v:G.t)for(auto&e:v.links)left[e.child]++;
   for(int i=0;i<int(G.t.size());i++){
      auto&u=mem[i];
      auto&t=G.t[i].links;
      if(t.empty())u.insert(Key{});
      for(auto&e:t){
         auto&child=mem[e.child];
         for(auto&k:child)u.insert(k+e.k);
         if(!--left[e.child])Set{}.swap(child);
      }
   }
   return move(mem[G.root]);
}
struct Pairs{
   unordered_map<Key,Siglist,Hash> index;
   vector<pair<Key,const Siglist*>> pairs;
   size_t count=0;
   void init(const Graph*g,int i,Key y){
      // Pair 0,1 contributes y minus its two residues.
      // Pair 2,3 contributes their sum.
      Span L;
      L.include(g[i^2].l);L.include(g[(i^2)+1].l);
      Set a=values(g[i]),b=values(g[i+1]);
      if(a.size()>b.size())a.swap(b);
      for(auto x:a)index[L.red(x)].push_back(i?x:Key{}-x);
      for(auto x:b){
         auto p=index.find(L.red(y-x));if(p==index.end())continue;
         auto&v=p->second;
         count+=v.size();
         pairs.push_back({i?x:y-x,&v});
      }
   }
   template<class Func>bool visit(Func f)const{
      for(auto&[a,s]:pairs)for(auto&b:*s)if(f(a+b))return true;
      return false;
   }
};
bool meets(const Pairs&A,const Pairs&B){
   if(A.count>B.count)return meets(B,A);
   if(!A.count)return false;
   Set sums;
   A.visit([&](const Key&k){sums.insert(k);return false;});
   return B.visit([&](const Key&k){return sums.count(k)!=0;});
}
int test(const Z&z,const Regular&w,Phases&p){
   Moments O(w,p,5);
   Span primitive;
   assert(p[6].cost==D5{});
   for(int i:{4,5}){
      Graph H;
      if(!H.init(p[i],O))return 1;
      O.y=O.y-H.r()-H.r();primitive.include(H.l);
   }
   O.project(primitive);
   Graph g[4];
   auto W=columns(z,w,p,O);
   Key y=O.y;
   for(int i=0;i<4;i++){
      if(!g[i].init(p[i],O,W))return 1;
      y=y-g[i].r();
   }
   for(int round=0;round<4;round++)for(int i=0;i<4;i++){
      Span l;
      for(int j=0;j<4;j++)if(i!=j)l.include(g[j].l);
      if(!restrict(g[i],l,y))return 1;
   }
   Pairs a,b;
   a.init(g,0,y);b.init(g,2,y);
   return meets(a,b)?0:2;
}

bool selected(const Z&z){
   Vec<3> m;
   for(int i=0;i<3;i++){
      assert((4*z[T+2+i])%P==0);
      m[i]=4*z[T+2+i]/P;
   }
   if(m==Vec<3>{2,4,2})return z[R+3]||(!z[V+2]&&!z[V+4]);
   if(m==Vec<3>{3,3,3})return z[T]==P&&z[T+1]==P&&!z[R]&&z[R+3];
   return m==Vec<3>{0,4,4}||m==Vec<3>{3,4,3};
}

template<class Action>void run(Action action){
   int tried=0,total=0;
   Vec<3> count{};
   set<int> orders;
   fourth1791::run([&](int j,const Basis&H,const Z&z,int mask,
            transfer::Evaluator&e,wjoint::Vacuum&v,Phases&p,bool miss,int signs){
      if(selected(z)){
         ++tried;
         int k=fourphase1791::test(z,e.w,p);
         count[k]++;
         if(k)return;
      }
      ++total;orders.insert(j);action(j,H,z,mask,e,v,p,miss,signs);
   });
   cout<<"Four phases "<<tried<<" "<<count[1]<<" "<<count[2]<<" "
       <<total<<" "<<orders.size()<<endl;
   assert(tried==236&&count[1]==98&&count[2]==92&&total==260&&orders.size()==22);
}
}
#ifndef OCT60_FOURPHASE_EXTRA
int main(){wide::init();energy1791::read();fourphase1791::run([](auto&&...){});}
#endif
