// C++17 with assertions. Test the exceptional orbit at precision 64.
#define OCTMULTISLOPE_INCLUDE
#include "octmultislope.cc"
namespace shift120 {
using namespace slopes120;

set<F> effective;
void collect_order(Basis W){
   auto S=Slice(strip(kernel(W,255),2),2,true);
   S.each([&](F z){
       if(C.good(z,2,true))effective.insert(normal(residue(z,16),16));
       return false;
   });
}
uint32_t canonical(F z){
   uint32_t c=pack4(normal(z,16));
   for(int g=1;g<8;g++){
       auto u=half(prod(act(g,rho),invrho));
       auto v=normal(mul(prod(u,u),act(g,z),16),16);
       c=min(c,pack4(v));
   }
   return c;
}
struct Test {
   int j,k;
   F Q;
   set<uint32_t> wanted;
   ll leaves=0;
   Test(int j):j(j),k(j==6?6:2),Q(j==6?power(E[3],3,128):E[(j^2)-1]){}
   bool valid(int n) const {return j==6?n%4==2:n%2;}
   void collect(){
       assert(normal(power(Q,128,128),128)==one);
       for(auto z:effective)for(int n=0;n<period0[(2^j)-1];n++)if(valid(n)){
           auto q=mul(z,power(residue(Q,16),n,16),16);
           if(coordinates(q,2)[k]%16)continue;
           auto y=normal(mul(q,power(base_m(286,16),95,16),16),16);
           wanted.insert(pack4(y));tor.targets.insert(pack4(y));
       }
   }
   void frames(){
       for(int l=0;l<L;l++){
           auto& t=step[l];t.setup(286);
           int r=t.p==5?4:0;
           for(int s=0;s<int(t.shifts.size());s++){
               F v=t.eval(one,t.shifts[s]);
               for(int d=0;d<8;d++){
                   int u=d^k^r;
                   t.tests[r!=0][s][d]=gcd_sf[d][u]*v[u]%t.p;
               }
           }
       }
   }
   void end(E7 a,int b){
       ++leaves;
       F z=mul(base_m(286,128),power(generators[7],2*b,128),128);
       for(int i=0;i<7;i++)z=mul(z,power(E[i],a[i],128),128);
       z=mul(z,prod(rho,rho),128);
       for(int n=0;n<128;n++)if(valid(n))
             assert(tr(mul(z,power(Q,n,128),128))%128!=64);
   }
   void visit(int l,E7 a,int b){
       if(l==L)return end(a,b);
       const auto& t=step[l];
       auto u=t.eval(t.base[b],a);
       for(int y=0;y<int(t.shifts.size());y++){
           auto& v=t.scan[y];
           ll r=0;for(int h=0;h<8;h++)r+=ll(u[h])*v[h];
           if(r%t.p)continue;
           E7 c;for(int h=0;h<7;h++)c[h]=a[h]+t.shifts[y][h];
           visit(l+1,c,b);
       }
   }
   void run(){
       set<uint32_t> canon;
       frames();
       for(auto y:wanted){
           F z;for(int l=0;l<8;l++)z[l]=(y>>(4*l))&15;
           uint32_t w=canonical(mul(z,base_m(286,16),16));
           if(!canon.insert(w).second)continue;
           for(auto [a,b]:tor.by.at(y))visit(0,a,b);
       }
       cout<<"Pair 2,"<<j<<", vanishing "<<k<<", residues "<<wanted.size()
           <<", orbits "<<canon.size()<<", lifts "<<leaves<<endl;
       assert(wanted.size()==192&&leaves==(j==3?2:0));
       assert(int(canon.size())==(j==3?28:j==6?24:40));
   }
};
void check(){
   prepare();C.init();normalizer=prod(generators[4],generators[4]);start();
   for(int i=0;i<8;i++)for(int j=0;j<8;j++)gcd_sf[i][j]=gcd(sf[i],sf[j]);
   for(int l=0;l<L;l++)step[l].init(primes[l],l?step[l-1].q:period0);
   for(int i=0;i<7;i++)
       assert(normal(power(E[i],step[L-1].q[i],128),128)==one);
   set<Basis> W;for(auto& A:orders(2))W.insert(orbit_order(A));
   assert(W.size()==1433);
   for(int i:indices)collect_order(*next(W.begin(),i-1));
   vector<Test> tests;
   for(int j:{3,6,7}){tests.emplace_back(j);tests.back().collect();}
   tor.run();
   for(auto& t:tests)t.run();
}
}
#ifndef OCTMULTISHIFT_INCLUDE
int main(){shift120::check();}
#endif
