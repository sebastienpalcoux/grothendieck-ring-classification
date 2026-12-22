// Two half masses at valuation seven, split by the denominator of V.
// C++17 with assertions. Inputs octmultisplit projections and
// octmultisymmetric signed lifts. Outputs signed lifts and one flag byte each.
#define OCTMULTISYMMETRIC_INCLUDE
#include "octmultisymmetric.cc"
namespace clip120 {
using namespace mirror120;
using mirror120::Profile;
using mirror120::Lists;
using mirror120::Value;
using split120::scale;
using split120::dual;
using split120::orth;
using split120::RP;

Lattice restrict_to_H(const Basis&E,int b){
   auto N=split120::recover(E);
   for(int g=1;g<=7;g++)if(sign(g,b)>0)for(int i=0;i<8;i++){
       F t{};
       for(int j=0;j<8;j++)t[j]=4*(basis[j]-act(g,basis[j]))[i];
       N.add(t);
   }
   auto R=orth(N);assert(RP::closed(R));return R;
}
struct Clip {
   map<pair<Basis,int>,Lattice> orders;
   map<tuple<Basis,int,F,F>,int> tests;
   map<Basis,int> index;
   vector<Basis> E;
   vector<int> status;
   int tighten(const LowRecord&r,const Signed&a,int l){
       auto z=split120::column(r,a,0);
       auto y=split120::column(r,a,1);
       auto[it,fresh]=tests.try_emplace(make_tuple(r.E,l,z,y));
       if(!fresh)return it->second;
       auto key=make_pair(r.E,l);
       auto q=orders.find(key);
       if(q==orders.end())q=orders.emplace(key,restrict_to_H(r.E,l^2)).first;
       auto L=scale(q->second,z,32);
       assert(L.contains(y));
       for(int g=0;g<8;g++)assert(L.contains(act(g,z)));
       auto N=dual(L);auto[j,b]=index.try_emplace(N,E.size());
       if(b)E.push_back(N);
       return it->second=j->second;
   }
   int test(const LowRecord&r,const Signed&a,int l){
       int i=tighten(r,a,l);
       if(i==int(status.size()))status.push_back(split120::status(E[i]));
       return i;
   }
};

// Check the common support as in the symmetric test, now allowing
// all generators from H and also two groups of two on a half.
bool common(const Lists&l,const Profile&p){
   for(auto&[m,A]:l.half){
       auto n=p.t.minus(m);if(n<m)continue;
       auto b=l.half.find(n);if(b==l.half.end())continue;
       for(auto&x:A)if(p.ok(x.x))for(auto&y:b->second)if(p.ok(x.x+y.x)){
           if(symmetric120::compatible(p,{x.block.row[0],x.block.row[1],
                              y.block.row[0],y.block.row[1]}))return true;
       }
   }
   return false;
}
struct Groups {
   map<tuple<Basis,int,F>,int> saved;
   map<pair<int,Basis>,GlobalLists> bank;
   map<Basis,Check> allowed;
   int test(const vector<Basis>&O,const LowRecord&r,const Basis&E,int l){
       auto&p=r.p;
       F key{l,p[10],p[11],p[12]>0,p[13]>0,p[9]==D,
            ll(D)*((D+p[9])/2+p[8])==2LL*p[8]*p[8]};
       auto[it,fresh]=saved.try_emplace(make_tuple(E,r.id,key));
       if(!fresh)return it->second;
       auto&k=it->second;
       auto b=allowed.try_emplace(E,E).first->second.allowed;
       if(!(b>>l&1))return k=3;
       System u;u.parity(O.at(r.id),E);u.known(p);
       if(!u.divisible(64))return k=3;
       assert(!(p[10]%2048));
       LocalLists A(u,l,p[10]/2048);
       auto&g=bank.try_emplace(make_pair(l,E),E,l).first->second;
       for(auto&plan:A.plans){
           int t=0;bool odd=false;
           for(auto&u:plan){
              t+=u[0]*u[2]*u[2];
              if((u[1]+u[2])%2)odd=true;
           }
           if(t==8&&!odd)continue;
           k=1;if(g.passes(plan))return k=2;
       }
       return k;
   }
};
struct Target {
   Energy energy;
   map<Basis,fork120::Values> values;
   map<array<int,17>,bool> power;
   int l(const LowRecord&r){
       int k=other(r.p);if(!k)return 0;
       auto&v=values.try_emplace(r.E,r.E).first->second;
       if(!v.valid)return 0;
       if(!v.possible())return k;
       if(r.p[11]!=-D/2)return 0;
       auto[it,fresh]=power.try_emplace(r.p);
       if(fresh)it->second=energy.proves(r.p,k);
       return it->second?k:0;
   }
};
void run(const char*prefixes,const char*src,const char*dst,const char*support){
   low120::init();
   second120::normalizer=prod(global120::generators[4],global120::generators[4]);
   uppermom::powers.init();uppermom::cosets.init();
   auto L=catalog(prefixes);auto O=basefour::orders(5,0);
   map<int,set<F>> seen;Target target;
   vector<int> companion(L.size(),-1);
   auto read=[&](auto fn){
       ifstream f(src,ios::binary);assert(f);
       Signed a;int n=0;
       while(a.read(f)){fn(a);++n;}
       assert(n==2616743&&f.eof());
   };
   read([&](const Signed&a){
       auto&r=L.at(a.pos-1);
       int&l=companion.at(a.pos-1);
       if(l<0)l=target.l(r);
       if(l)seen[a.pos].insert(column(r,a));
   });
   map<int,set<F>> common_x;
   for(auto&[pos,X]:seen){
       auto&r=L.at(pos-1);
       Lists l(pairmask(r),r,O.at(r.id),X,false);
       map<Profile,bool> t;
       for(auto&[p,b]:l.tests)t[p]=common(l,p);
       for(auto&x:X)if(t.at(Profile(r,l.i,l.j,x)))common_x[pos].insert(x);
   }
   cout<<"Common "<<seen.size()<<" "<<common_x.size()<<endl;
   ofstream f(dst,ios::binary),g(support,ios::binary);
   assert(f&&g);
   int left=0;
   set<int>P,I;set<Basis>E;
   Clip C;Groups G;map<int,array<int,10>> counts;
   read([&](const Signed&a){
       auto&r=L.at(a.pos-1);
       int l=companion.at(a.pos-1);int flag=0;
       if(l){
           auto&n=counts[l];++n[0];
           if(common_x[a.pos].count(column(r,a)))flag=1;
           int i=C.test(r,a,l),k=C.status[i];
           n[1+k]++;
           if(!k||k==3){
               int t=G.test(O,r,C.E.at(i),l);
               if(t==2||t==3)flag|=2;
               if(t==3)n[9]++;
           }
           if(!flag)return;
           n[5+flag]++;
       }
       a.write(f);g.put(char(flag));
       P.insert(a.pos);I.insert(r.id);E.insert(r.E);
       ++left;
   });
   f.close();g.close();assert(f&&g);
   cout<<"Restricted "<<C.orders.size()<<" "<<C.E.size()<<" "<<G.saved.size()<<endl;
   for(auto&[k,n]:counts){
       cout<<"Clip "<<k;for(int x:n)cout<<" "<<x;cout<<endl;
   }
   cout<<"Left "<<P.size()<<" "<<I.size()<<" "<<E.size()<<" "<<left<<endl;
}
}
#ifndef OCTMULTICLIP_INCLUDE
int main(int argc,char**argv){
   assert(argc==5);
   clip120::run(argv[1],argv[2],argv[3],argv[4]);
}
#endif
