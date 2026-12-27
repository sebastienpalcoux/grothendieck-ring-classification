// The parity pairs of the four columns.
// C++17 with assertions. Same three inputs as octmultiquarterlink.
#define OCTMULTIQUARTERLINK_INCLUDE
#include "octmultiquarterlink.cc"

namespace quarterglobal120 {
using namespace quarterlink120;
using quarterlink120::Input;
void run(const char*prefix,const char*frame,const char*third){
  Input A(prefix,frame,third);
  map<array<int,2>,int>pairs;
  A.each([&](int m,const Low&u,const Traits&){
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
  });
  for(auto&[k,n]:pairs)cout<<"Pair "<<k[0]<<" "<<k[1]<<" "<<n<<endl;

}
}
#ifndef OCTMULTIQUARTERGLOBAL_INCLUDE
int main(int n,char**v){
   assert(n==4);quarterglobal120::run(v[1],v[2],v[3]);
}
#endif
