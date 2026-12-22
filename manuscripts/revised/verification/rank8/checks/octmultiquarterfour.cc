// The denominator four on the four odd quarter masses.
// C++17 with assertions. Arguments: projections and quarterframe records.
#define OCTMULTIQUARTERPROPAGATE_INCLUDE
#include "octmultiquarterpropagate.cc"
namespace quarterfour120 {
using namespace twins120;
using twins120::Datum;
using twins120::Traits;
using twins120::XList;
using twins120::Low;
using twins120::Banks;
using quarterprop120::Source;

// Up to sign modulo pi^6, where 4 has valuation 8.
int cl(F z){
   auto w=times2(z,power(rho,2,4),4);
   int a=0,b=0;
   for(int x:w){a=4*a+x;b=4*b+rem2(-x,4);}
   return min(a,b);
}
int cl(Z z){return cl(four120::Space::cv(z));}

struct Grid{
   vector<Datum> Q;
   static int mask(int q,int g){
      int m=0;
      for(int i=1;i<8;i++)if(sign(i^label[q],g)>0)m|=1<<i;
      return m;
   }
   Grid(const Traits&t,Low u){
      t.tighten(u);
      for(int i=2;i<6;i++)u.vanish(i+7);
      for(int q=2;q<6;q++){
         XList X(t,q);
         for(int g=0;g<8;g++)if(g!=2)X.begin(u,mask(q,g),g?4:8);
         for(auto&d:X.rows){
            int k=2;while(!d.t[k])k++;
            if(k!=q)continue;
            auto C=local_row(d.x);
            bool ok=true;
            for(int g=1;g<8;g++)
                if(PS::sval(C[g]-C[0]*U(sign(g,4)))<d.n+6)ok=false;
            if(!ok)continue;
            int n=0;
            for(int i=2;i<6;i++)if(d.t[i]){
               assert(d.t[i]*d.s==8);
               n++;
            }
            assert(n==d.s/2&&d.n%4==0);
            Q.push_back(d);
         }
      }
   }
};
void run(const char*prefix,const char*src){
   Source A(prefix,src);
   int total=0,beta=0;set<int> seen;
   map<pair<int,int>,int> rows;
   for(int j=0;j<int(A.A.size());j++){
      auto&a=A.A[j];auto&r=A.L.at(a.pos-1);auto b=mass(r);
      int w=bmin(b),e=A.index(j,w);assert(e>=0);
      Traits t(r,a,w);
      for(int g=1;g<8;g++)assert(PS::sval(t.C[g]-t.C[0]*U(sign(4,g)))>=6);
      assert(cl(t.C[0])==cl(::one));
      if(seen.insert(e).second){
          Banks B(A.R.E[e]);
          for(auto&v:B.get(0,0)){
              assert(cl(v.z)==cl(2*phi-::one));
              ++beta;
          }
      }
      if(b[5]!=8)continue;
      ++total;
      assert(w==2);
      Grid G(t,A.system(e,j));
      for(auto&d:G.Q)rows[{d.s,d.n}]++;
   }
   cout<<"Induction tests "<<A.A.size()<<" "<<seen.size()<<" "<<beta<<endl;
   cout<<"Four "<<total<<endl;
   for(auto&[k,n]:rows)cout<<"Groups "<<k.first<<" "<<k.second<<" "<<n<<endl;
}
}
#ifndef OCTMULTIQUARTERFOUR_INCLUDE
int main(int n,char**v){
   assert(n==3);quarterfour120::run(v[1],v[2]);
}
#endif
