#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <vector>
using I=long long;using W=__int128_t;
I discmod(I a,I b,I m){return ((a*a*b*b-4*(a*a*a+b*b*b)+18*a*b-27)%m+m)%m;}
struct Wheel{
 int M;
 std::vector<std::vector<int>> residues;
 std::vector<std::vector<bool>> allowed;
 Wheel(int m):M(m),residues(m),allowed(m,std::vector<bool>(m)){
   std::vector<bool> squares(m);
   for(int a=0;a<m;++a)squares[I(a)*a%m]=true;
   for(int a=0;a<m;++a)for(int b=0;b<m;++b)if(squares[discmod(a,b,m)]){
    residues[a].push_back(b);allowed[a][b]=true;
   }
 }
};
int main(int argc,char**argv){
 if(argc<2||argc>3)return 2;I cap=std::atoll(argv[1]);if(cap<4||cap>1000003)return 2;
 I acap=(argc==3?std::atoll(argv[2]):cap);if(acap<4||acap>cap)return 2;
 const Wheel main(16*3*5*7),wm(11*13),wn(17*19);
 for(I a=4;a<acap;++a){
    auto& row=main.residues[a%main.M];auto& rm=wm.allowed[a%wm.M];auto& rn=wn.allowed[a%wn.M];
    for(I t=a/main.M*main.M;t<cap;t+=main.M)for(I h:row){
      I b=t+h;if(b<=a||b>=cap||!rm[b%wm.M]||!rn[b%wn.M])continue;
      W ab=W(a)*b;W d=ab*ab-4*(W(a)*a*a+W(b)*b*b)+18*ab-27;
      if(d<=0)continue;I r=std::sqrt((long double)d);
      while(W(r+1)*(r+1)<=d)++r;while(W(r)*r>d)--r;
      if(W(r)*r==d)std::cout<<a<<" "<<b<<" "<<r<<"\n";
    }
 }
}
