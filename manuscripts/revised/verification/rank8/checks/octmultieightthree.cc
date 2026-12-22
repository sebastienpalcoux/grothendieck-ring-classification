// The surviving projections and the additional coefficient at (8,120).
// C++17 with assertions. Arguments are the j=2 file and a temporary
// output file to be used as input to octmultieightthreeunits.cc.
#define OCTMULTIEIGHTSHORT_INCLUDE
#include "octmultieightshort.cc"
namespace short120 {
struct Third:LowUnits{
    using LowUnits::LowUnits;
    set<tuple<int,F,F>> records;
    set<Basis> seen;
    int count3=0,count7=0;
    bool touched=false;
    // Use representatives of alpha/rho^2 and beta/rho^2.
    // Restore every possible relative odd scalar on beta.
    void projective(Basis E,const Spectral&spec){
       if(!seen.insert(E).second)return;
       for(auto&x:E)x=2*x;
       using Key=tuple<Sums,Coordinates,int>;
       map<Key,set<pair<F,int>>> src;
       for(auto p:units(E,255)){
          auto y=coord(p->val,2,7);
          int w=coord(p->val,1,1)[0];
          F z=residue(divide(divide(p->val)),16);
          assert(times2(z,factor,32)==p->val);
          for(int a=1;a<16;a+=2){
              Key k{sums(*p,2,7,255),{rem2(a*y[0],32),rem2(a*y[1],32)},rem2(a*w,32)};
              src[k].insert({residue(a*z,16),p->code});
          }
       }
       for(auto p:units(E,150))if(p->sg==1){
          int w=coord(p->val,1,1)[0];
          F z=residue(divide(divide(p->val)),16);
          assert(times2(z,factor,32)==p->val);
          for(int s:{1,-1}){
             Key k{sums(*p,2,7,254),coord(p->val,2,7),rem2(s*w,32)};
             auto u=src.find(k);if(u==src.end())continue;
             for(auto&[a,q]:u->second)if(!spec.removes({4,1,separator(q),p->code!=q})){
                assert(p->code==4375&&q==4428);
                records.emplace(s,z,a);
             }
          }
       }
    }
    bool prefix(const Prefix&p) override{
       touched=false;
       return LowUnits::prefix(p);
    }
    void visit(const Assignment&s)override{
       auto old=passed;
       LowUnits::visit(s);
       if(passed==old)return;
       auto m=profile(rows->at(index-1));
       int h=find(begin(cases),end(cases),m)-begin(cases);
       if(h<2||h>6)return;
       if(!touched){
          ++(h==2?count7:count3);
          touched=true;
       }
       if(h==2)projective(s.E,initial.table[m]);
    }
    void emit(ostream&out){
       cout<<"Projections "<<count3<<" "<<count7<<endl;
       cout<<"Residues "<<records.size()<<endl;
       for(auto&[s,a,b]:records){
          out<<s;
          for(auto x:a)out<<" "<<x;
          for(auto x:b)out<<" "<<x;
          out<<'\n';
       }
    }
};
}
#ifndef OCTMULTIEIGHTTHREE_INCLUDE
int main(int n,char**c){
   assert(n==3);
   low120::init();short120::setup_short();
   ifstream in(c[1]),f("octmultiregular.txt");assert(in&&f);
   reg120::Reduction B(f);
   short120::Third h(B);h.run(in);
   ofstream out(c[2]);assert(out);h.emit(out);
   out.close();assert(out);
}
#endif
