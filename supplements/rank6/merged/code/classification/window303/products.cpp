// Test nonnegative integral multiplication in the span of the first six powers.
// Input: keys of ordinary self-dual multiplication matrices from project.cpp.
#include <algorithm>
#include <array>
#include <iostream>
#include <set>
using namespace std;
using Row=array<long long,6>;
using Mat=array<Row,6>;
using Key=array<int,15>;
using Vec=array<long long,4>;
const int cap_mult=15;
const array<int,10> lefts={1,1,1,1,2,2,2,3,3,4};
const array<int,10> rights={1,2,3,4,2,3,4,3,4,4};
Mat multiply(const Mat& a,const Mat& b){
 Mat out{};
 for(int i=0;i<6;i++)for(int j=0;j<6;j++)for(int k=0;k<6;k++)out[i][j]+=a[i][k]*b[k][j];
 return out;
}
bool possible(const Mat& M){
 array<Mat,6> powers{};
 for(int i=0;i<6;i++)powers[0][i][i]=1;
 for(int r=1;r<6;r++)powers[r]=multiply(powers[r-1],M);
 array<Vec,6> columns{};
 for(int k=0;k<6;k++)for(int r=2;r<6;r++)columns[k][r-2]=powers[r][0][k];
 // The order only changes the speed of the meet-in-the-middle search.
 array<int,4> indices={1,2,3,4};
 sort(indices.begin(),indices.end(),[&](int a,int b){return columns[a]<columns[b];});
 const auto &a=columns[indices[0]], &b=columns[indices[1]],
            &c=columns[indices[2]], &d=columns[indices[3]];
 set<Vec> left;
 for(int i=0;i<=cap_mult;i++)for(int j=0;j<=cap_mult;j++){
  Vec v;for(int r=0;r<4;r++)v[r]=i*a[r]+j*b[r];
  left.insert(v);
 }
 for(int i=1;i<5;i++)for(int j=i;j<6;j++){
  Vec target;
  for(int r=0;r<4;r++)target[r]=powers[r+2][i][j]-(i==j)*columns[0][r]-M[i][j]*columns[5][r];
  if(*min_element(target.begin(),target.end())<0)return false;
  bool hit=false;
  for(int v=0;v<=cap_mult && !hit;v++){
   Vec tmp;for(int r=0;r<4;r++)tmp[r]=target[r]-v*c[r];
   if(*min_element(tmp.begin(),tmp.end())<0)break;
   for(int w=0;w<=cap_mult;w++){
    Vec rem;for(int r=0;r<4;r++)rem[r]=tmp[r]-w*d[r];
    if(*min_element(rem.begin(),rem.end())<0)break;
    if(left.count(rem)){hit=true;break;}
   }
  }
  if(!hit)return false;
 }
 return true;
}
int main(){
 Key k{};
 while(cin>>k[0]){
  for(int i=1;i<15;i++)cin>>k[i];
  Mat m{};m[5][5]=k[0];m[0][5]=m[5][0]=1;
  for(int i=1;i<=4;i++)m[i][5]=m[5][i]=k[i];
  for(int i=0;i<10;i++)m[lefts[i]][rights[i]]=m[rights[i]][lefts[i]]=k[5+i];
  if(possible(m)){for(int v:k)cout<<v<<' ';cout<<'\n';}
 }
}
