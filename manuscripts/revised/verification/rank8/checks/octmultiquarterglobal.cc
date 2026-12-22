// Global induction ratios and the parity pairs of the four columns.
// C++17 with assertions. Same three inputs as octmultiquarterlink.
#define OCTMULTIQUARTERLINK_INCLUDE
#include "octmultiquarterlink.cc"

namespace quarterglobal120 {
using namespace quarterlink120;
using quarterlink120::Input;
using twins120::Banks;
void run(const char*prefix,const char*frame,const char*third){
  Input A(prefix,frame,third);
  set<Basis>seen;
  map<array<int,2>,int>pairs;
  map<int,int>regular,global;
  A.each([&](int m,const Low&u,const Traits&t){
    int h=0;
    for(int i=2;i<6;i++)for(int j=i+1;j<6;j++){
       edge120::System::Row r{};r[14+i]=r[14+j]=128;
       auto T=u.T;if(!T.add(r))h|=1<<(label[i]^label[j]);
    }
    pairs[{m,h}]++;
    assert(h==2||h==32);
    for(int i=2;i<6;i++)for(int j=i+1;j<6;j++)if(h>>(label[i]^label[j])&1){
       edge120::System::Row r{};r[14+i]=r[14+j]=128;
       auto T=u.T;assert(!T.add(r));
    }
    XList B(t);B.begin(u,254,8);
    for(auto&d:B.rows)if(d.n%4==0&&d.t[2]==1&&d.t[3]==1&&d.t[4]==1&&d.t[5]==2-m){
       auto y=local_row(d.x);
       bool ok=true;
       for(int g=1;g<8;g++)if(PS::sval(y[g]-y[0]*U(sign(4,g)))<d.n+6)ok=false;
       if(!ok)continue;
       ++regular[d.n];
       assert(d.n<=8);
       auto c=four120::Space::cv(y[0].divide(d.n/4));
       assert(residue(c,2)==::one||residue(c,2)==residue(::one+basis[3]-3*::x,2));
    }
  });
  for(auto&[k,n]:pairs)cout<<"Pair "<<k[0]<<" "<<k[1]<<" "<<n<<endl;
  for(auto&[k,n]:regular)cout<<"Regular "<<k<<" "<<n<<endl;
  for(int j=0;j<(int)A.A.size();j++){
    int e=A.index(j,3);
    if(e<0||!seen.insert(A.R.E.at(e)).second)continue;
    Banks B(A.R.E[e]);
    for(int n:{0,4,8}){
       F v=power(half(power(rho,4,1024)),n/4,16);
       for(auto&x:B.get(254,n)){
          F y=times2(v,x.z,4);
          if(residue(y,2)!=::one&&residue(y,2)!=residue(::one+basis[3]-3*::x,2))continue;
          for(int h=1;h<8;h++)
              assert(times2(act(h,y)-sign(4,h)*y,power(rho,2,4),4)==F{});
          ++global[n];
       }
       B.M.clear();
    }
  }
  cout<<"Systems "<<seen.size()<<endl;
  for(auto&[k,n]:global)cout<<"Units "<<k<<" "<<n<<endl;
}
}
#ifndef OCTMULTIQUARTERGLOBAL_INCLUDE
int main(int n,char**v){
   assert(n==4);quarterglobal120::run(v[1],v[2],v[3]);
}
#endif
