// The signed pair condition in the norm-six budget.
#define OCT60_YNORM_EXTRA
#include "oct60ynorm.cc"

namespace contactpair1791{
using namespace gg;
namespace ts=twosupport1791;
using Phases=span1791::Phases;
using M=pair<F,F>;
M add(const M&a,const M&b,int sign=1){
    return {gain::reduce(a.first+sign*b.first,16),gain::reduce(a.second+sign*b.second,32)};
}
M moment(const F&a){
    F d=expand(a,G[2])*inverse(a);
    return {gain::reduce(d,16),gain::reduce(d*d,32)};
}
M pair_sum(M a){
    return add(a,{expand(a.first,G[1]),expand(a.second,G[1])});
}
void exclude(const Basis&A,const wjoint::Vacuum&v){
    Basis B=gain::sum_order(A);
    vector<F> L;
    for(int i=0;i<8;i++)L.push_back(mon(i));
    gain::restrict_to(L,B,32);
    for(int i=0;i<8;i++)L.push_back(mon(i,16));
    Basis D=hnf(L);
    set<M> single,pair,contact,target;
    set<int> classes;
    auto visit=[&](auto&&self,int i,F a)->void{
        if(i<8){
            for(int j=0;j<16;j+=D[i][i],a=a+D[i])self(self,i+1,a);
            return;
        }
        a=gain::reduce(a,16);
        if(residue(a)!=one||ts::projective(a,16)!=a||rem(pairing(a,one),32))return;
        bool minus=!a[0]&&!a[2]&&!a[4]&&!a[6];
        for(auto c:ts::classes16(a)){
            classes.insert(c.code);
            M b=moment(a),p=pair_sum(b);
            if(minus&&c.neg)single.insert(b);
            pair.insert(p);
            if(c.code==510)contact.insert(p);
        }
    };
    visit(visit,0,{});
    assert((classes==set<int>{120,128,129,262,263,510}));
    for(auto&a:single)for(auto&b:single)pair.insert(add(a,b));
    for(auto&q:v.q){
        M x=moment(q);
        M r=add({(-8)*x.first,8*x.second},pair_sum(x),-1);
        for(auto&h:contact)target.insert(add(r,h,-1));
    }
    for(auto&a:pair)for(auto&b:pair)assert(!target.count(add(a,b)));
    assert(single.size()==64&&pair.size()==72&&contact.size()==4&&target.size()==4);
}

int force(const Regular&w,Phases&p,const set<vector<const Orbit*>>&lists){
   using namespace fourphase1791;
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
   vector<Extra> W;
   for(auto&v:lists){
       Extra t{p[0].cost,{}};
       for(auto e:v){
          assert(below(e->cost,t.cap));
          t.cap=minus5(t.cap,e->cost);t.k=t.k+O.keys.at(e);
       }
       W.push_back(t);
   }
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

int test(const Basis&H,const Regular&w,Phases&p){
    auto rows=ynorm1791::list(H,p[0]);
    int n=0;const Orbit*K=nullptr;
    for(auto&x:rows)if(x.t!=0){
        ++n;if(!K)K=x.o;assert(x.o==K);
        assert(x.t==4&&x.n==8&&x.k==2);
        for(int j=0;j<4;j++){
            assert(abs(x.c[2*j])==4&&!x.c[2*j+1]);
            assert(x.c[2*j]==-x.c[(2*j+4)%8]);
        }
        assert(4*x.o->cost[0]==p[0].cost[0]);
    }
    assert(n==8);
    auto q=p[0];q.cost[0]=0;
    sixnorm1791::Search a(w,q);
    int t=0;
    auto canonical=[](ts::R c){
        c[8]=c[9]=0;auto b=c;
        for(int h=0;h<8;h++)b=min(b,ts::change(c,h,1));
        return b;
    };
    map<ts::R,const Orbit*> ids;
    for(auto o:p[0].rows)ids[canonical(ts::row(o->rows[0],0,0))]=o;
    set<vector<const Orbit*>> lists;
    a.inspect([&](const Vec<6>&v){
        ++t;bool even=false;
        map<ts::R,int> counts;
        for(int h:v)if(h>=0)for(auto&b:a.options[h].rows){
            auto&c=b.first;
            if(!((c[0]*c[0]+c[1]*c[1])&1))even=true;
            ++counts[canonical(c)];
        }
        if(!even)return;
        vector<const Orbit*> u(4,K);
        for(auto&[c,x]:counts){
             auto e=ids.at(c);
             int k=e->rows.size();assert(x%k==0);
             u.insert(u.end(),x/k,e);
        }
        lists.insert(u);
    });
    if(!lists.empty())assert(force(w,p,lists));
    assert((t==74&&lists.size()==3)||(t==232&&lists.empty()));
    return t;
}
template<class Action>void run(Action action){
    int total=0,cut=0,shorter=0;set<int> orders;
    const energy1791::Key triple={32,32,24,24,24,0,0,32,32,-16,-16,-16};
    ynorm1791::run([&](int j,const Basis&H,const Z&z,int mask,
           transfer::Evaluator&e,wjoint::Vacuum&v,Phases&p,bool miss,int signs){
        if(energy1791::profile(z)==triple&&j==56){
            for(int k=2;k<5;k++)assert(!z[V+k]);
            if(!cut)exclude(H,v);
            assert(fiveorbit1791::classes5(e.w,p,true)==16);
            int t=test(H,e.w,p);if(t==74)++shorter;
            ++cut;return;
        }
        ++total;orders.insert(j);action(j,H,z,mask,e,v,p,miss,signs);
    });
    cout<<"Contact pair "<<cut<<" "<<total<<" "<<orders.size()<<endl;
    assert(shorter==4&&cut==6&&total==166&&orders.size()==10);
}
}
#ifndef OCT60_CONTACTPAIR_EXTRA
int main(){wide::init();energy1791::read();contactpair1791::run([](auto&&...){});}
#endif
