// The regular orbits of units, at v_2(D)=13/2.
// C++17, assertions enabled. Input is the j=2 projection of octmultisparse.
#define OCTMULTISHORTGROUPS_INCLUDE
#include "octmultishortgroups.cc"

namespace short120 {
// Recover the parity of the exponent of sqrt(5) at the projective
// class z (with rho^2 removed). The mask is checked to be unique.
using Opts=set<pair<int,int>>;
int five(F z){
    z=normal(z,16);
    auto& c=six120::C;int b=-1;
    for(int t:c.coarse[pack3(z)]){
       auto w=normal(mul(z,c.masks[t].inv,16),16);
       auto h=c.H.find(pack4(w));if(h==c.H.end())continue;
       assert(h->second.size()==1&&b==-1);
       b=(t>>1)&1;
    }
    assert(b>=0);return b;
}
// Redo the regular calculation on the final E. Record the sign
// index and whether the parities at five differ.
Opts pairs(Basis E,int pair,const Spectral&spec){
   Opts o;
   for(auto&v:E)v=2*v;
   int j=pair%10;
   using K=std::pair<int,Sums>;
   map<K,set<std::pair<int,int>>> C;
   auto e=[](const Point*p){return five(residue(divide(divide(p->val)),16));};
   for(auto p:units(E,255)){
      C[{project(coord(p->val,2,j)),sums(*p,2,j,255)}].insert({p->code,e(p)});
   }
   for(auto p:units(E,254)){
      int h=p->sg;
      if(h==2||h==j)continue;
      for(auto&[b,r]:C[{project(coord(p->val,2,j)),sums(*p,2,j,254)}])
          if(!spec.removes({8,h,separator(b),p->code!=b}))
             o.insert({h,r^e(p)});
   }
   return o;
}
// Put u at binary index 1 just before the two active u values.
// The last free congruence forces divisibility by the returned power.
int grid(const SearchRows&A){
   Tri<21> G(M);
   for(auto a:A.G.A){swap(a[0],a[18]);G.add(a);}
   G.reduce();
   for(int j=19;j<=20;j++)assert((64*(G.A[j][19]+G.A[j][20]))%(unsigned)M==0);
   auto&r=G.A[18];
   int d=r[18],a=rem2(ll(64)*(r[19]+r[20]),M);
   assert(a%d==0);
   return gcd(rem2(a/d,M/d),M/d);
}

struct FreeUnits:Visitor{
    Reduction& initial;
    map<pair<Basis,Profile>,Opts> cache;
    explicit FreeUnits(Reduction&R):initial(R){}
    const vector<LowRecord>* rows=nullptr;
    int index=0,last=-1,lastp=-1;
    Tri<21> H{M};
    int total=0,first=0,second=0;
    static constexpr Profile A={28,16,16,32,0,16,16,32,0,32,0,16,16,-8,24,-8,-4};
    static constexpr Profile B={24,32,0,16,16,16,16,32,0,32,0,16,16,-16,16,8,-12};
    bool tested=false;
    bool prefix(const Prefix&p)override{
       auto&r=rows->at(index++);
       assert(r.id==p.id&&r.E==p.E);
       tested=false;
       int t=modes(r);
       k=probe::inv[t%10];
       if(last!=r.id||lastp!=t){H=common(p.b);last=r.id;lastp=t;}
       return true;
    }
    void visit(const Assignment&s)override{
       ++total;
       auto&r=rows->at(index-1);
       auto p=reg120::profile(r);
       auto[it,f]=cache.try_emplace({s.E,p});
       if(f)it->second=pairs(s.E,modes(r),initial.table[p]);
       auto&z=it->second;
       if(z.empty())return;
       assert(r.p[7]==0&&modes(r)==27);
       if(p==A){
          assert((z==Opts{{1,0}}));
          ++first;
          if(!tested){
             SearchRows g(r,H);
             assert(grid(g)%64==0);
             tested=true;
          }
       }else{
          assert(p==B&&(z==Opts{{4,1}}));
          ++second;
       }
    }
    void run(istream&in){
       auto O=basefour::orders(5,2);assert(O.size()==7418);
       LowRecord r;
       map<int,vector<LowRecord>> G;
       int all=0,n=0;ll lifts=0;
       while(r.read(in)){
          ++all;int p=modes(r);
          if(!p||p==36)continue;
          for(auto t:initial.apply(r))if(t.type==8){
             G[r.id].push_back(r);
             ++n;lifts+=r.ny;break;
          }
       }
       assert(all==14151&&in.eof());
       cout<<"Regular "<<n<<" "<<lifts<<endl;
       Counts c{};Bounds32 cost;
       for(auto&[id,R]:G){
          rows=&R;index=0;
          low120::replay(2,O.at(id),R,cost,c,*this);
          assert(index==int(R.size()));
       }
       cout<<"Signed "<<total<<" "<<cache.size()<<" "<<first<<" "<<second<<endl;
    }
};
}
#ifndef OCTMULTIEIGHTUNIT_INCLUDE
int main(int n,char**c){
   assert(n==2);
   low120::init();short120::setup_short();
   ifstream in(c[1]),f("octmultiregular.txt");assert(in&&f);
   reg120::Reduction B(f);
   short120::FreeUnits h(B);h.run(in);
}
#endif
