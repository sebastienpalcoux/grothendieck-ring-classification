// C++17. Assertions for the complementary rows at precision 64.
#define OCTMULTIGAMMA_INCLUDE
#include "octmultigamma.cc"
namespace rows120 {
using namespace gamma120;
void solve(int id,Basis W){
    if(id<1120||id>1151)return;
    UC T(W,F{});
    for(int l:{2,2+3,2+6}){
        VecU x{};x[l]=1;
        T.raw.push_back(x);
    }
    auto H=echelon(T.raw,RU);
    gamma120::divides(H,0,128);
    gamma120::divides(H,3,64);
    gamma120::divides(H,9,64);
    gamma120::divides(H,6,16);
    cout<<id<<" complementary rows passed"<<endl;
}
}
#ifndef OCTMULTIROWS_INCLUDE
int main(){spec120::foreach(rows120::solve);}
#endif
