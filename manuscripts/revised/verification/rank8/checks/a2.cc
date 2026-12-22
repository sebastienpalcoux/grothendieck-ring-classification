// Integer certificate for R_15. Build e.g.
// g++ -std=c++17 -O3 a2.cc -o a2 && ./a2 < a2.txt
// The first part generates proposals. All tests are integer tests.
#include "verification.hpp"
#include <algorithm>
#include <array>
#include <cfloat>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>
using namespace std;
void req(bool ok) { if(!ok){ cerr<<"Failed certificate\n"; exit(1); } }
using Int=__int128;
using Small=long long;
#if defined(EXTENDED) || LDBL_MANT_DIG < 64
using Real=__float128;
#else
using Real=long double;
#endif
template<class T> struct Z {
 T x=0,y=0;
 Z()=default;
 Z(T x_,T y_=0):x(x_),y(y_){}
 Z bar()const{return {x,-y};}
 Z operator+(Z b)const{return {x+b.x,y+b.y};}
 Z operator-(Z b)const{return {x-b.x,y-b.y};}
 Z operator*(Z b)const{return {x*b.x-y*b.y,x*b.y+y*b.x};}
 Z& operator+=(Z b){x+=b.x;y+=b.y;return *this;}
};
using C=Z<Real>;
using Num=Z<Small>;
using Wide=Z<Int>;
template<class E> struct Mat {
 int n=0,m=0;
 vector<E> a;
 Mat(int n_=0,int m_=0):n(n_),m(m_),a(n*m){}
 E& operator()(int i,int j){return a[i*m+j];}
 E operator()(int i,int j)const{return a[i*m+j];}
};
using M=Mat<C>;
using Q=Mat<Num>;
constexpr int N=16;
int D[N][N][N],H[N][N],K[N][N];
vector<int> adj[N],child[N];
int dual(int i){return (i%4<2)?i:(i^4);}
constexpr int order[]={0,8,1,9,2,3,6,7,10,11,13,14,15,5,12,4};
vector<pair<int,int>> tree;
void graph(){
 int top[4][4][8]={
 {{1},{0,1},{0,0,1},{0,0,0,1}},
 {{0,1},{1,1,1,1,0,0,1,1},{0,1,3,4,0,1,2,3},{0,1,4,4,0,1,3,4}},
 {{0,0,1},{0,1,3,4,0,1,2,3},{0,2,8,10,1,3,8,10},{0,3,10,12,0,4,10,12}},
 {{0,0,0,1},{0,1,4,4,0,1,3,4},{0,3,10,12,0,4,10,12},{0,4,12,15,1,4,12,15}}};
 int B[8][8]={},P[8][8]={};
 string words[]={"0","01","1235","12356","4","45","1567","12567"};
 for(int i=0;i<8;i++){
  for(char c:words[i])B[i][c-'0']=1;
  P[i][i]=1;
 }
 int T[8][8];for(int i=0;i<8;i++)for(int j=0;j<8;j++)T[i][j]=B[i][j];
 for(int i=0;i<8;i++){
  int j=i;while(j<8&&!T[j][i])j++;
  req(j<8);swap(T[i],T[j]);swap(P[i],P[j]);
  int a=T[i][i];req(abs(a)==1);
  for(int k=0;k<8;k++){T[i][k]*=a;P[i][k]*=a;}
  for(j=0;j<8;j++)if(j!=i){
   int b=T[j][i];
   for(int k=0;k<8;k++){T[j][k]-=b*T[i][k];P[j][k]-=b*P[i][k];}
  }
 }
 for(int s=0;s<8;s++)for(int i=0;i<8;i++)for(int j=0;j<8;j++)
  D[s][i][j]=top[s%4][i%4][j^((s^i)&4)];
 for(int s=0;s<8;s++)for(int i=0;i<8;i++)for(int j=0;j<8;j++)
  for(int a=0;a<8;a++)for(int b=0;b<8;b++)
   D[s][i+8][j+8]+=P[i][a]*D[s][a][b]*B[b][j];
 for(int s=0;s<8;s++)for(int i=0;i<8;i++)for(int j=0;j<8;j++){
  D[8+s][i][8+j]=D[dual(i)][8+s][8+j];
  D[8+s][8+i][j]=D[j][8+i][8+s];
 }
 for(int i=0;i<N;i++)for(int j=0;j<N;j++){
  H[i][j]=D[8][i][j];K[i][j]=D[i][8][j];
  req(H[i][j]==D[8][j][i]&&K[i][j]==D[j][8][i]);
  req((H[i][j]==0||H[i][j]==1)&&(K[i][j]==0||K[i][j]==1));
  if(H[i][j])child[i].push_back(j);
  if(K[i][j])adj[i].push_back(j);
 }
 for(int s=0;s<N;s++)for(int i=0;i<N;i++)for(int j=0;j<N;j++){
  int a=0,b=0,c=0,d=0;
  for(int t=0;t<N;t++){
   a+=D[s][i][t]*K[t][j];b+=K[i][t]*D[s][t][j];
   c+=D[s][i][t]*H[t][j];d+=H[s][t]*D[t][i][j];
  }
  int e=0;for(int t=0;t<N;t++)for(int r=0;r<N;r++)e+=D[s][i][t]*H[t][r]*K[r][j];
  req(a==b&&a<=58&&c==d&&c<=58&&e<=227);
  req(D[0][i][j]==(i==j));
  req(0<=D[s][i][j]&&D[s][i][j]<=15&&D[s][0][j]==(s==j));
 }
 vector<int> nodes{0};int depth[N]={};
 for(size_t i=0;i<nodes.size();i++){
  int a=nodes[i];
  for(int b:adj[a])if(b&&!depth[b]){
   nodes.push_back(b);tree.push_back({a,b});
   depth[b]=depth[a]+1;req(depth[b]<=8);
  }
 }
 req(nodes.size()==N);
 int d[N]={};d[0]=1;
 for(int i:order){
  req(d[i]&&d[i]<=9);
  for(int j:child[i])if(!d[j])d[j]=d[i]+1;
 }
}
struct Arrow {int u,k;};
vector<Arrow> edges;
int ind[N][N];
int pos(int u,int t){return N*u+t;}
int arr(int u,int k,int t,int h){return 48*ind[u][k]+ind[t][h];}
constexpr int other=16;
int dim(int s,int u,int a){return D[s==other?8:s][u][a];}
int gen(int i){return i<8?8:other;}
int width(int i,int u,int t){
 int n=0;
 for(int a:child[t])n+=D[i][u][a];
 return n;
}
template<class E> using Blocks=vector<Mat<E>>;
Blocks<C> A[17];
Real readnum(){
 string s;req(bool(cin>>s));Real q=0;
 for(char a:s)if(a!='-')q=q*10+(a-'0');
 for(int j=0;j<34;j++)q/=10;
 return s[0]=='-'?-q:q;
}
void readcells(){
 for(int i=0;i<N;i++)for(int j:adj[i]){
  ind[i][j]=int(edges.size());edges.push_back({i,j});
 }
 req(edges.size()==48);
 for(int i=0;i<=other;i++){
  A[i].resize(48*48);
  for(auto [u,k]:edges)for(auto [t,h]:edges){
   M& R=A[i][arr(u,k,t,h)];
   R=M(dim(i,k,h),dim(i,u,t));
   if(i==0&&u==t&&k==h)R(0,0)=C(1);
  }
 }
 int num=0;
 for(int p:{8,other})for(int u=0;u<N;u++)for(int h=0;h<N;h++)
  for(int t:child[u])if(K[t][h])for(int k:adj[u])if(H[k][h]){
   Real x=readnum(),y=readnum();
   A[p][arr(u,k,t,h)](0,0)=C(x,y);num++;
  }
 string extra;req(num==1008&&!(cin>>extra));
}
M adjoint(const M& X,bool bar=true){
 M Y(X.m,X.n);
 for(int a=0;a<X.n;a++)for(int b=0;b<X.m;b++)Y(b,a)=bar?X(a,b).bar():X(a,b);
 return Y;
}
void addmul(M& Z,const M& X,const M& Y){
 req(X.m==Y.n&&X.n==Z.n&&Y.m==Z.m);
 for(int i=0;i<X.n;i++)for(int k=0;k<X.m;k++){
  C x=X(i,k); if(x.x||x.y)for(int j=0;j<Y.m;j++)Z(i,j)+=x*Y(k,j);
 }
}
M operator*(const M& X,const M& Y){M Z(X.n,Y.m);addmul(Z,X,Y);return Z;}
M product(int i,int u,int k,int t,int h){
 M B(width(i,k,h),width(i,u,t));
 int off=0;
 for(int a:child[t]){
  int row=0;
  for(int b:child[h]){
   if(K[a][b]){
    C c=A[gen(i)][arr(a,b,t,h)](0,0);
    const M& F=A[i][arr(u,k,a,b)];
    for(int r=0;r<F.n;r++)for(int s=0;s<F.m;s++)B(row+r,off+s)=F(r,s)*c;
   }
   row+=D[i][k][b];
  }
  off+=D[i][u][a];
 }
 return B;
}
Real sqroot(Real x){
 Real y=sqrtl((long double)x);
 for(int i=0;i<3;i++)y=(y+x/y)/2;
 return y;
}
void frame(M& U,vector<M>& candidates){
 for(int n=0;n<U.m;n++){
  Real high=0;int a=-1,b=-1;
  for(int i=0;i<int(candidates.size());i++){
   const M& Y=candidates[i];
   for(int j=0;j<Y.m;j++){
    Real h=0;
    for(int k=0;k<U.n;k++){C c=Y(k,j);h+=c.x*c.x+c.y*c.y;}
    if(h>high){high=h;a=i;b=j;}
   }
  }
  req(high>Real(1.e-5));Real scale=1/sqroot(high);
  for(int k=0;k<U.n;k++)U(k,n)=candidates[a](k,b)*C(scale);
  for(M& Y:candidates)for(int j=0;j<Y.m;j++){
   C z;for(int k=0;k<U.n;k++)z+=U(k,n).bar()*Y(k,j);
   for(int k=0;k<U.n;k++)Y(k,j)=Y(k,j)-U(k,n)*z;
  }
 }
}
bool known[17]={true,false,false,false,false,false,false,false,true};
Blocks<C> split(int i,int j){
 req(known[i]);
 Blocks<C> U(N*N);
 for(int a=0;a<N;a++)for(int b=0;b<N;b++)
  U[pos(a,b)]=M(width(i,a,b),D[j][a][b]);
 U[pos(0,j)](0,0)=C(1);
 for(auto [u,k]:tree)for(int h=0;h<N;h++)if(D[j][k][h]){
  M& Y=U[pos(k,h)];
  vector<M> V;
  for(int t:adj[h])if(D[j][u][t]){
   M X=product(i,u,k,t,h)*U[pos(u,t)];
   if(known[j])addmul(Y,X,adjoint(A[j][arr(u,k,t,h)]));
   else V.push_back(move(X));
  }
  if(!known[j])frame(Y,V);
 }
 if(!known[j]){
  for(auto [u,k]:edges)for(auto [t,h]:edges)if(D[j][u][t]&&D[j][k][h])
   A[j][arr(u,k,t,h)]=adjoint(U[pos(k,h)])*product(i,u,k,t,h)*U[pos(u,t)];
  known[j]=true;
 }
 return U;
}
Blocks<C> cupprop(int i){
 int s=dual(i);
 Blocks<C> T(N*N);
 for(int u=0;u<N;u++)for(int t=0;t<N;t++){
  req(D[s][u][t]==D[i][t][u]);
  T[pos(u,t)]=M(D[s][u][t],D[i][t][u]);
 }
 T[pos(0,s)](0,0)=C(1);
 for(auto [u,k]:tree)for(int h=0;h<N;h++)if(D[s][k][h])
  for(int t:adj[h])if(D[s][u][t])
   addmul(T[pos(k,h)],A[s][arr(u,k,t,h)]*T[pos(u,t)],adjoint(A[i][arr(t,h,u,k)],false));
 return T;
}

// Exact tests begin here. The preceding matrices are rounded once.
constexpr Small L=Small(1)<<58;
constexpr Int L2=Int(L)*L;
constexpr Small scale=100000000000LL;
constexpr Small wt[]={scale,1425902031354,4223687942714,5179344056703,
 scale,1425902031354,4223687942714,5179344056703,
 390627960002,5179344056703,3733059982712,2407157951358,
 390627960002,5179344056703,3733059982712,2407157951358};
Small quantize(Real x){req(x>=-1.1L&&x<=1.1L);return Small(x*L+(x<0?-.5L:.5L));}
Blocks<Num> convert(const Blocks<C>& A){
 Blocks<Num> B;B.reserve(A.size());
 for(const M& X:A){
  Q Y(X.n,X.m);
  for(size_t i=0;i<X.a.size();i++){
   Num t(quantize(X.a[i].x),quantize(X.a[i].y));
   req(abs(t.x)<=2*L&&abs(t.y)<=2*L);Y.a[i]=t;
  }
  B.push_back(move(Y));
 }
 return B;
}
Wide mul(Num a,Num b){
 return {Int(a.x)*b.x-Int(a.y)*b.y,Int(a.x)*b.y+Int(a.y)*b.x};
}
Small approx(Int a){
 Int b=a/L;req(-2*L<=b&&b<=2*L);return Small(b);
}
Int bound(Wide a){return max({a.x,-a.x,a.y,-a.y});}
unsigned long long tests[5]={};
void check(Wide z,int which){
 Int b=bound(z);
 if(b>(L2>>(which==3?34:54))){
  cerr<<"Failure at test "<<which<<" ("<<tests[which]<<") error "
      <<(long double)b/(long double)L2<<"\n";
  exit(1);
 }
 tests[which]++;
}
void gram(const Q& X,int which,Int target=L2){
 req(X.n==X.m&&X.n<=58);
 for(int r=0;r<X.m;r++)for(int c=0;c<=r;c++){
  Wide w;
  for(int t=0;t<X.n;t++)w+=mul(X(t,r).bar(),X(t,c));
  if(c==r)w.x-=target;
  check(w,which);
 }
}
Blocks<Num> F[17];
void checkA(int s){
 for(int u=0;u<N;u++)for(int h=0;h<N;h++){
  int n=0;for(int t:adj[h])n+=dim(s,u,t);
  req(n<=58);Q V(n,n);int ix=0;
  for(int t:adj[h]){
   int iy=0;
   for(int k:adj[u]){
    const Q& X=F[s][arr(u,k,t,h)];
    req(X.n==dim(s,k,h)&&X.m==dim(s,u,t)&&iy+X.n<=n&&ix+X.m<=n);
    if(s==0&&X.n&&X.m)req(u==t&&k==h&&X(0,0).x==L&&!X(0,0).y);
    for(int a=0;a<X.n;a++)for(int b=0;b<X.m;b++)V(iy+a,ix+b)=X(a,b);
    iy+=X.n;
   }
   req(iy==n);ix+=dim(s,u,t);
  }
  gram(V,0);
 }
}
void checkU(int i,const array<Blocks<Num>,N>& U){
 for(int u=0;u<N;u++)for(int t=0;t<N;t++){
  int n=width(i,u,t);req(n<=58);Q V(n,n);int ix=0;
  for(int j:child[i]){
   const Q& X=U[j][pos(u,t)];
   req(X.n==n&&X.m==D[j][u][t]&&ix+X.m<=n);
   for(int a=0;a<n;a++)for(int b=0;b<X.m;b++){
    V(a,ix+b)=X(a,b);
    if(!u)req(X(a,b).x==L&&!X(a,b).y);
   }
   ix+=X.m;
  }
  req(ix==n);gram(V,1);
 }
 for(auto [u,k]:edges)for(auto [t,h]:edges){
  int m=width(i,u,t),n=width(i,k,h);
  if(!m||!n)continue;
  Q B(n,m);int x=0;
  for(int a:child[t]){
   int y=0;
   for(int b:child[h]){
    if(K[a][b]){
     Num c=F[gen(i)][arr(a,b,t,h)](0,0);
     const Q& X=F[i][arr(u,k,a,b)];
     for(int r=0;r<X.n;r++)for(int s=0;s<X.m;s++){
      Wide z=mul(c,X(r,s));B(y+r,x+s)=Num(approx(z.x),approx(z.y));
     }
    }
    y+=D[i][k][b];
   }
   x+=D[i][u][a];
  }
  for(int j:child[i]){
   const Q& X=U[j][pos(u,t)];const Q& Y=U[j][pos(k,h)];
   const Q& T=F[j][arr(u,k,t,h)];
   for(int a=0;a<n;a++)for(int b=0;b<X.m;b++){
    Wide p,q;
    for(int c=0;c<m;c++)p+=mul(B(a,c),X(c,b));
    for(int c=0;c<Y.m;c++)q+=mul(Y(a,c),T(c,b));
    check(p-q,2);
   }
  }
 }
}
void checkcup(int i,const Blocks<Num>& T){
 int s=dual(i);
 req(T[pos(0,s)](0,0).x==L&&!T[pos(0,s)](0,0).y);
 for(int u=0;u<N;u++)for(int t=0;t<N;t++){
  Int a=(Int(1)<<44)*wt[t]*scale/(Int(wt[i])*wt[u]);
  req((0<a&&a<=(Int(1)<<45))||D[s][u][t]==0);
  if(D[s][u][t])gram(T[pos(u,t)],3,a<<72);
 }
 for(auto [u,k]:edges)for(auto [t,h]:edges){
  const Q& X=T[pos(u,t)];const Q& Y=T[pos(k,h)];
  const Q& P=F[s][arr(u,k,t,h)];const Q& R=F[i][arr(t,h,u,k)];
  for(int a=0;a<Y.n;a++)for(int b=0;b<X.m;b++){
   // Adjoint of T(u,t) R^tr = P^* T(k,h).
   Wide p,q;
   for(int c=0;c<X.n;c++)p+=mul(R(a,c).bar(),X(b,c).bar());
   for(int c=0;c<Y.m;c++)q+=mul(Y(c,a).bar(),P(c,b));
   check(p-q,4);
  }
 }
}
#ifndef A2_LIBRARY
int main(){
 graph();readcells();
 for(int s:{0,8,other}){F[s]=convert(A[s]);checkA(s);}
 for(int i:order){
  array<Blocks<Num>,N> U;
  for(int j:child[i]){
   bool fresh=!known[j];
   U[j]=convert(split(i,j));
   if(fresh){F[j]=convert(A[j]);checkA(j);}
  }
  checkU(i,U);
 }
 for(int i=0;i<8;i++)checkcup(i,convert(cupprop(i)));
 cout<<"A2";
 for(auto a:tests)cout<<" "<<a;
 cout<<"\n";
}
#endif
