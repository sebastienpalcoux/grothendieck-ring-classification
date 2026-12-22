// Angular estimates on the two short groups at (8,24).
// C++17 with assertions, input is the j=2 file of octmultisparse.
#define OCTMULTIEIGHTSHORT_INCLUDE
#include "octmultieightshort.cc"
namespace short120 {
struct At24:LowUnits{
  using LowUnits::LowUnits;
  int touched[9]{};
  virtual void active(int h,const Assignment&s,const LowRecord&r){}
  void visit(const Assignment&s)override{
     auto old=passed;
     LowUnits::visit(s);
     if(old==passed)return;
     auto&r=rows->at(index-1);
     auto m=profile(r);
     int h=find(begin(cases),end(cases),m)-begin(cases);
     if(h!=4&&h!=5)return;
     assert(modes(r)==23&&k==4);
     if(!tested){
         ++touched[h];
         // Put u_60 immediately before u_24,u_8.
         SearchRows x(r,H);Tri<21> G(M);
         for(auto a:x.G.A){swap(a[1],a[18]);G.add(a);}
         G.reduce();
         auto&f=G.A[18];
         for(U v=0;v<M;v++)
            if(!((v*f[18]+64*(f[19]+f[20]))&(M-1)))
               assert(v%32==0);
         tested=true;
     }
     active(h,s,r);
  }
  void counts(){
     cout<<"At24 "<<touched[4]<<" "<<touched[5]<<endl;
  }
};
}
#ifndef OCTMULTIEIGHTANGLE_INCLUDE
int main(int n,char**c){
    assert(n==2);
    low120::init();short120::setup_short();
    ifstream in(c[1]),f("octmultiregular.txt");assert(in&&f);
    reg120::Reduction B(f);
    short120::At24 h(B);h.run(in);h.counts();
}
#endif
