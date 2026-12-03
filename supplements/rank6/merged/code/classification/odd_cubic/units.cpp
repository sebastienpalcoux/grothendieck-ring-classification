#include <cmath>
#include <cstdint>
#include <iostream>
using I=std::int64_t;
int main(){
 bool squares[256]={};
 for(int i=0;i<256;i++)squares[i*i%256]=true;
 for(I a=4;a<=900;a++)for(I b=4;3*b<=a*a;b++){
   const I disc=a*a*b*b-4*a*a*a-4*b*b*b+18*a*b-27;
   if(disc<=0 || !squares[disc%256] || a==b)continue;
   I t=std::sqrt((long double)disc); while((t+1)*(t+1)<=disc)++t;while(t*t>disc)--t;
   if(t*t==disc)std::cout<<a<<" "<<b<<" "<<t<<"\n";
 }
}
