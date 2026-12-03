#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <vector>
#include <array>
#include <set>
#include <algorithm>
using I=long long; using W=__int128_t;
I floor_sqrt(W x) { I r=std::sqrt((long double)x);while(W(r)*r>x)--r;while(W(r+1)*(r+1)<=x)++r;return r; }
bool square(W x) { if(x<0)return false;I r=floor_sqrt(x);return W(r)*r==x;}
int main(int argc,char** argv){
 if(argc!=3)return 2;
 I cap=std::atoll(argv[1]),h=std::atoll(argv[2]);if(cap<2||cap>1000000||h<1||h>100)return 2;
 I maxA=cap+3*h, maxC=cap*h*h*h, maxR=cap*h+h*h;
 std::vector<int> sp(maxA+1);
 for(I i=2;i<=maxA;++i)if(!sp[i])for(I j=i;j<=maxA;j+=i)if(!sp[j])sp[j]=i;
 for(I A=5;A<=maxA;++A){
    std::vector<std::pair<I,I>> div{{1,1}};I a=A;
    while(a>1){I p=sp[a],e=0;while(a%p==0){++e;a/=p;} W pow=1,st=1;
      auto prev=div;for(int j=1;j<=4*e;++j){pow*=p;if(j%2)st*=p;if(pow>maxC)break;
      for(auto [c,v]:prev) if(c*pow<=maxC)div.push_back({I(c*pow),I(v*st)});} }
    std::set<std::pair<I,I>> found;
    for(auto [C,step]:div){if(C<16*A)continue;
      I rup=std::min({maxR,A*A/4,C/4+4,h*A+h*h});
      auto add=[&](I B,I R,I L){
        I v=B-R;if(v<=0||4*v>A*A||A*A-2*v-4*R<=0||B>3*h*A+3*h*h)return;
        W w=W(v)*v-4*W(A)*C+4*W(v)*R+16*W(C);
        if(w<=0||(!square(w)&&!square(w*L)))return;
        W z=cap;
        if(4*z<A||6*z*z-3*A*z+B<0||4*z*z*z-3*A*z*z+2*B*z-C<0||z*z*z*z-A*z*z*z+B*z*z-C*z+C<0)return;
        found.emplace(B,C);};
      if(C==A*A){for(I B=3*A;B<=std::min(A*A/4+2*A,3*h*A+3*h*h);B+=A){
        I R=2*A,L=A*A-4*(B-R);if(L>0&&!square(L))add(B,R,L);}}
      I lo=2*floor_sqrt(C);
      for(I R=step*((lo+step-1)/step);R<=rup;R+=step){
        I L=R*R-4*C;if(L<=0||square(L))continue;
        W num=W(C)*(A*R-C-A*A);if(num<=0||num%L)continue;
        I B=R+num/L;if(W(B)*B%C)continue;add(B,R,L);
      }
    }
    for(auto [B,C]:found)std::cout<<A<<" "<<B<<" "<<C<<"\n";
 }
}
