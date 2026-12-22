// Excluding a regular group of valuation zero. C++17 with assertions.
// Inputs: projection list, quarterframe and quarterthird records.
#define OCTMULTIQUARTERLINK_INCLUDE
#include "octmultiquarterlink.cc"
namespace quartereight120 {
using namespace quarterlink120;
using twins120::Banks;
using twins120::XList;
using twins120::Traits;
void run(const char*prefix,const char*frame,const char*third){
  quarterlink120::Input A(prefix,frame,third);
  map<int,int> possible; F classes{}; int groups=0,rows=0;
  for(int j=0;j<int(A.A.size());j++){
    auto&a=A.A[j];auto&r=A.L.at(a.pos-1);
    if(mass(r)[5]!=8)continue;
    int e=A.index(j,3);assert(e>=0);
    auto[it,b]=possible.try_emplace(e,0);
    if(b){
       Banks K(A.R.E[e]);
       F pi=power(rho,2,4);
       for(auto&w:K.get(254,0)){
          F z=times2(w.z,2*phi-::one,4);
          bool ok=true;
          for(int h:{1,2,4})if(times2(z-act(h,z),pi,4)!=F{})ok=false;
          if(!ok)continue;
          assert(w.k==1||w.k==5);
          it->second|=1<<w.k;
          ++classes[w.k];
       }
    }
    assert(it->second==0||it->second==2||it->second==32);
    if(it->second!=2)continue;
    ++groups;
    auto u=A.system(e,j);
    Traits t(r,a,3);t.tighten(u);
    assert(abs(t.X[0])==16);
    for(int i=2;i<6;i++)u.vanish(7+i);
    XList X(t);X.begin(u,254,8);
    for(auto&d:X.rows){
       if(d.n||d.t[2]!=1||d.t[3]!=1||d.t[4]!=1||abs(d.t[5])!=1)continue;
       auto C=local_row(d.x);bool ok=true;
       for(int g=1;g<8;g++)if(PS::sval(C[g]-C[0]*U(sign(4,g)))<6)ok=false;
       if(!ok)continue;
       assert(abs(d.x[0])==16);
       ++rows;
    }
  }
  cout<<"Regular lattices "<<possible.size()<<" "<<classes[1]<<" "<<classes[5]<<endl;
  cout<<"Regular rows "<<groups<<" "<<rows<<endl;
}
}
int main(int argc,char**argv){
    assert(argc==4);quartereight120::run(argv[1],argv[2],argv[3]);
}
