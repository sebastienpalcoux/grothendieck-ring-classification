// Exact integer certificate for the quaternion ring. Compile e.g.
// c++ -O3 -std=c++17 a1.cc -o a1 && ./a1 < a1.txt
#include "verification.hpp"
#include <algorithm>
#include <array>
#include <cstdlib>
#include <iostream>
#include <vector>
using namespace std;
using Int = __int128;
constexpr long long M=10000000000LL;
constexpr Int M2=Int(M)*M, M3=M2*M;
constexpr int S=1000000;
constexpr int dim[4]={S,11742018,9009968,7595754};
void require(bool b){ if(!b){ cerr<<"Certificate failed\n"; exit(1); } }
struct Z { Int x=0,y=0; };
Z bar(Z a){return {a.x,-a.y};}
Z operator+(Z a,Z b){return {a.x+b.x,a.y+b.y};}
Z operator-(Z a,Z b){return {a.x-b.x,a.y-b.y};}
Z operator*(Z a,Z b){return {a.x*b.x-a.y*b.y,a.x*b.y+a.y*b.x};}
Z operator*(Z a,Int n){return {a.x*n,a.y*n};}
Int bound(Z a){return max({a.x,-a.x,a.y,-a.y});}

int N[8][8][8];
int dual(int a){return (a%4==0)?a:(a^4);}
void ring(){
  // Ordinary tensor on 111,112,113,122,123,133,222,223,233,333.
  int L[4][4][4]={}, data[]={6,4,4,4,3,2,2,2,2,2}, n=0;
  for(int i=1;i<4;i++)for(int j=i;j<4;j++)for(int k=j;k<4;k++)
    L[i][j][k]=data[n++];
  // a^2=b^2=c^2=-1, b=ac, ca=-b.
  int H[4][4]={{1,1,1,1},{1,-1,-1,1},{1,1,-1,-1},{1,-1,1,-1}};
  for(int a=0;a<8;a++)for(int b=0;b<8;b++)for(int c=0;c<8;c++){
    int i=a%4,j=b%4,k=c%4;
    array<int,3>w={i,j,k};
    sort(w.begin(),w.end());
    int l=(w[0]==0)?int(w[1]==w[2]):L[w[0]][w[1]][w[2]];
    int h=(i^j)==k?H[i][j]:0;
    if((a^b^c)&4)h=-h;
    require(l>=abs(h) && (l+h)%2==0 && l+h<=6);
    N[a][b][c]=(l+h)/2;
  }
}
int phase(int a,int b,int c,int r,int j,int m){
  int h=r^j^m;
  return (r*c+2*(a*b*c+(a+b+c)*(r*j+m*h)+a*(b+c)*m))%4;
}
void phases(){
  for(int i=0;i<64;i++){
    int r=i&1,s=i>>1&1,t=i>>2&1,u=i>>3&1,v=i>>4&1,m=i>>5;
    int q=r^s^t^u^v,k=s^t^u,n=r^s^m,l=n^t^q;
    for(int e=0;e<16;e++){
      int a=e&1,b=e>>1&1,c=e>>2&1,d=e>>3;
      int x=a^b^r,p=b^c^m,y=c^d^u;
      int shortpath=phase(x,c,d,s,t,u)+phase(a,b,y,r,k,v);
      int longpath=phase(a,b,c,r,s,m)+phase(a,p,d,n,t,l)+phase(b,c,d,m,l,u);
      require((shortpath-longpath-r*u-2*(r*s*t+u*v*q-m*(n*t+l*q)))%4==0);
    }
  }
}
struct Step { int i,e,f; };
struct Block{
  vector<Step> left,right;
  int L[8][3][3],R[8][3][3];
  vector<Z> value;
  int size() const {return int(left.size());}
  Z at(int p,int r,int s,int q,int t,int u) const {
    return value[L[p][r][s]*size()+R[q][t][u]];
  }
};
Block F[8][8][8][8];
long long entries=0,unitarychecks=0,pentagonchecks=0,cupchecks=0;
int largestF=0,largestP=0;
void load(){
  Z I[4]={{1,0},{0,1},{-1,0},{0,-1}};
  // First read the representative triples, then translate by the semion.
  for(int pass=0;pass<2;pass++)
  for(int a=0;a<8;a++)for(int b=0;b<8;b++)for(int c=0;c<8;c++)for(int z=0;z<8;z++){
    if(int((a|b|c)>=4)!=pass)continue;
    Block &B=F[a][b][c][z];
    for(int p=0;p<8;p++){
      for(int r=0;r<N[a][b][p];r++)for(int s=0;s<N[p][c][z];s++){
        B.L[p][r][s]=B.left.size(); B.left.push_back({p,r,s});
      }
      for(int t=0;t<N[b][c][p];t++)for(int u=0;u<N[a][p][z];u++){
        B.R[p][t][u]=B.right.size(); B.right.push_back({p,t,u});
      }
    }
    require(B.left.size()==B.right.size() && B.size()<=35);
    largestF=max(largestF,B.size());
    for(auto [p,r,s]:B.left)for(auto [q,t,u]:B.right){
      Z w;
      if(pass==0){
        if(a*b*c==0)w={M*Int(B.L[p][r][s]==B.R[q][t][u]),0};
        else{
          long long x,y;
          require(bool(cin>>x>>y));
          w={x,y}; require(bound(w)<=M);
          entries++;
        }
      }else{
        int A=a/4,D=b/4,C=c/4;
        const auto &base=F[a%4][b%4][c%4][z^((a^b^c)&4)];
        int j=phase(A,D,C,A^D^(p/4),(p^c^z)/4,(b^c^q)/4);
        w=base.at(p^((a^b)&4),r,s,q^((b^c)&4),t,u)*I[j];
      }
      B.value.push_back(w);
    }
  }
  cin>>ws;
  require(cin.eof() && entries==38179);
}
void unitary(){
  for(auto &a:F)for(auto &b:a)for(auto &c:b)for(auto &B:c){
    int n=B.size();
    for(int i=0;i<n;i++)for(int j=0;j<n;j++){
      Z z;
      for(int k=0;k<n;k++)z=z+B.value[i*n+k]*bar(B.value[j*n+k]);
      require(bound(z-Z{i==j?M2:0,0})<=M2/10000000);
      unitarychecks++;
    }
  }
}
void cups(){
  for(int i=0;i<8;i++)for(int j=0;j<8;j++)for(int x=0;x<8;x++){
    int a=dual(i),b=dual(j),m=N[i][x][j];
    require(m==N[a][j][x] && m==N[x][b][a]);
    auto &L=F[a][i][x][x]; auto &R=F[x][b][j][x];
    for(int s=0;s<m;s++)for(int t=0;t<m;t++){
      Z p,q;
      for(int k=0;k<m;k++){
        p=p+bar(L.at(0,0,0,j,s,k))*L.at(0,0,0,j,t,k);
        q=q+R.at(a,s,k,0,0,0)*bar(R.at(a,t,k,0,0,0));
      }
      Int A=dim[i%4],B=dim[j%4],X=dim[x%4];
      require(bound(p*(A*X)-Z{s==t?B*S*M2:0,0})<=B*S*M2/100000);
      require(bound(q*(B*X)-Z{s==t?A*S*M2:0,0})<=A*S*M2/100000);
      cupchecks+=2;
    }
  }
}
struct Path { int x,u,r,s,t; };
void pentagon(){
  // Left paths ((ab)c)d, right paths a(b(cd)), common output z.
  for(int a=0;a<4;a++)for(int b=0;b<4;b++)for(int c=0;c<4;c++)for(int d=0;d<4;d++)
  for(int z=0;z<8;z++){
    vector<Path> L,R;
    for(int x=0;x<8;x++)for(int u=0;u<8;u++){
      for(int r=0;r<N[a][b][x];r++)for(int s=0;s<N[x][c][u];s++)for(int t=0;t<N[u][d][z];t++)
        L.push_back({x,u,r,s,t});
      for(int r=0;r<N[c][d][x];r++)for(int s=0;s<N[b][x][u];s++)for(int t=0;t<N[a][u][z];t++)
        R.push_back({x,u,r,s,t});
    }
    require(L.size()==R.size() && L.size()<=402);
    largestP=max(largestP,int(L.size()));
    for(auto [x,y,A,B,C]:L)for(auto [u,v,D,E,G]:R){
      Z P,Q;
      for(int l=0;l<N[x][u][z];l++)
        P=P+F[x][c][d][z].at(y,B,C,u,D,l)*F[a][b][u][z].at(x,A,l,v,E,G);
      for(int p=0;p<8;p++)for(int r=0;r<N[b][c][p];r++)
        for(int s=0;s<N[a][p][y];s++)for(int t=0;t<N[p][d][v];t++)
          Q=Q+F[a][b][c][y].at(x,A,B,p,r,s)*F[a][p][d][z].at(y,s,C,v,t,G)
             *F[b][c][d][v].at(p,r,t,u,D,E);
      require(bound(P*M-Q)<=M3/10000000);
      pentagonchecks++;
    }
  }
}
int main(){
  ring(); phases(); load(); unitary(); cups(); pentagon();
  cout<<"A1 "<<entries<<" "<<unitarychecks<<" "<<cupchecks<<" "<<pentagonchecks
      <<" "<<largestF<<" "<<largestP<<"\n";
}
