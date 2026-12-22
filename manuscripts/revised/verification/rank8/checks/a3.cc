// Algebra in the category of a2.cc. Run
// g++ -O3 -std=c++17 a3.cc -o a3 && ./a3 a2.txt a3.txt
#include "verification.hpp"
#include <fstream>
#define A2_LIBRARY
#include "a2.cc"
constexpr int S[]={0,2,3,6,7}, E[]={2,3,6,7};
constexpr Small R=Small(1)<<50;
constexpr Int R2=Int(R)*R;
Blocks<Num> incl[16];
ostream& dec(ostream& o,Int n){
 req(n>=0);
 if(n>=10)dec(o,n/10);
 return o<<char('0'+int(n%10));
}
void replay(const char* file){
 ifstream table(file);req(bool(table));auto saved=cin.rdbuf(table.rdbuf());
 graph();readcells();cin.rdbuf(saved);
 for(int s:{0,8,other}){F[s]=convert(A[s]);checkA(s);}
 for(int i:order){
  array<Blocks<Num>,N> U;
  for(int j:child[i]){
   bool fresh=!known[j];
   U[j]=convert(split(i,j));
   if(fresh){F[j]=convert(A[j]);checkA(j);}
   if((i==0&&j==8)||(i==8&&j==1)||(i==1&&j==9)||(i==9&&j>=2&&j!=4&&j!=5))
    incl[j]=U[j];
  }
  checkU(i,U);
 }
 for(int i=0;i<8;i++)checkcup(i,convert(cupprop(i)));
}
Num truncate58(Wide w){
 Int x=w.x/L,y=w.y/L;
 req(-16*R<=x&&x<=16*R&&-16*R<=y&&y<=16*R);
 return Num(Small(x),Small(y));
}
using Vec=vector<Num>;
Vec z[8][8][8];
int nwords=0;
Vec pull(istream& file,int b,int a,int c){
 if(!b){
  if(a!=c)return {};
  Small u,v;
  req(bool(file>>u>>v));req(-8*R<=u&&u<=8*R&&-8*R<=v&&v<=8*R);
  nwords++;return {Num(u,v)};
 }
 int p=(b==8?0:(b==1?8:(b==9?1:9)));
 Vec x;
 for(int t:child[c]){
  Vec v=pull(file,p,a,t);
  x.insert(x.end(),v.begin(),v.end());
 }
 const Q& T=incl[b][pos(a,c)];
 req(T.n==int(x.size())&&T.m==D[b][a][c]);
 Vec y(T.m);
 for(int j=0;j<T.m;j++){
  Wide w;
  for(int i=0;i<T.n;i++)w+=mul(T(i,j).bar(),x[i]);
  y[j]=truncate58(w);
 }
 return y;
}
void multiplication(const char* file){
 ifstream words(file);req(bool(words));
 for(int a:E)for(int b:E)for(int c:S)if(D[b][a][c])
  z[a][b][c]=pull(words,b,a,c);
 string extra;req(nwords==3532&&!(words>>extra));
 for(int a:S)z[a][0][a]=z[0][a][a]={Num(R,0)};
 Int n[8]={};
 for(int a:S)for(int b:S)for(int c:S){
  req(int(z[a][b][c].size())==D[b][a][c]);
  Int q=0;
  for(Num w:z[a][b][c])q+=mul(w,w.bar()).x;
  req(q<=64*R2&&(z[a][b][c].empty()||q>=R2));
  n[c]+=q;
  dec(cout,q)<<"\n";
 }
 for(int c:S)req(188*R2<n[c]&&n[c]<190*R2);
}
struct Slice{Q m[N];};
using Family=array<Slice,N*N>;
// Transport one column z[i][j][y]. At (u,t), m[a] has row indices
// in F_i(u,a) and F_j(a,t) and column index in F_y(u,t).
void transport(int i,int j,int y,Family& T){
 Q& root=T[pos(0,y)].m[i];root=Q(D[j][i][y],1);
 req(root.a.size()==z[i][j][y].size());
 root.a=z[i][j][y];
 constexpr int path[][2]={{0,8},{8,1},{1,9},{9,2},{9,3},{9,6},{9,7}};
 for(const auto& [u,k]:path)for(int h=0;h<N;h++){
  if(k<8&&k>1&&(h>=8||h%4==1||h==4))continue;
  int d=D[y][k][h];
  if(!d)continue;
  // First multiply by the adjoint of the arrow of F_y.
  Q V[N][N];
  for(int t:adj[h])if(D[y][u][t]){
   const Q& C=F[y][arr(u,k,t,h)];
   for(int a=0;a<N;a++)if(D[i][u][a]&&D[j][a][t]){
    const Q& Y=T[pos(u,t)].m[a];
    req(Y.n==D[i][u][a]*D[j][a][t]&&Y.m==C.m&&C.n==d);
    Q& X=V[a][t];X=Q(Y.n,d);
    for(int r=0;r<Y.n;r++)for(int p=0;p<d;p++){
     Wide q;
     for(int s=0;s<C.m;s++)q+=mul(Y(r,s),C(p,s).bar());
     X(r,p)=truncate58(q);
    }
   }
  }
  // Next apply F_j and then F_i, retaining just the output arrow u->k.
  for(int b=0;b<N;b++){
   int f=D[i][k][b],g=D[j][b][h];if(!f||!g)continue;
   Mat<Wide> Y(f,g*d);
   for(int a:adj[b]){
    int m=D[i][u][a];if(!m)continue;
    Mat<Wide> X(m*g,d);
    for(int t:adj[h]){
     if(!D[y][u][t]||!D[j][a][t])continue;
     const Q& W=V[a][t];const Q& B=F[j][arr(a,b,t,h)];
     for(int v=0;v<m;v++)for(int r=0;r<g;r++)for(int s=0;s<B.m;s++){
      Num c=B(r,s);
      for(int p=0;p<d;p++)X(v*g+r,p)+=mul(c,W(v*B.m+s,p));
     }
    }
    Q W(m,g*d);
    for(size_t r=0;r<X.a.size();r++)W.a[r]=truncate58(X.a[r]);
    const Q& A=F[i][arr(u,k,a,b)];
    for(int p=0;p<f;p++)for(int r=0;r<m;r++){
     Num c=A(p,r);
     for(int t=0;t<g*d;t++)Y(p,t)+=mul(c,W(r,t));
    }
   }
   Q& out=T[pos(k,h)].m[b];out=Q(f*g,d);
   for(size_t r=0;r<Y.a.size();r++)out.a[r]=truncate58(Y.a[r]);
  }
 }
}
int count3[3]={};
void bound3(Wide w,int i){
 count3[i]++;
 if(bound(w)>(R2>>36)){
  cerr<<"algebra "<<i<<" failed, error "<<(long double)bound(w)/(long double)R2<<"\n";
  exit(1);
 }
}
void testproduct(int b,int c){
 vector<Family> T(8);
 for(int y:S)if(D[c][b][y])transport(b,c,y,T[y]);
 for(int a:E)for(int d:S)for(int x=0;x<8;x++){
  int m=D[b][a][x],n=D[c][x][d];
  for(int r=0;r<m;r++)for(int s=0;s<n;s++){
   Wide P,Q;
   if(!z[a][b][x].empty())P=mul(z[a][b][x][r],z[x][c][d][s]);
   for(int y:S)if(D[c][b][y]&&D[y][a][d]){
    const auto& M=T[y][pos(a,d)].m[x];
    req(M.n==m*n&&M.m==D[y][a][d]);
    for(int i=0;i<M.m;i++)Q+=mul(M(r*n+s,i),z[a][y][d][i]);
   }
   bound3(P-Q,0);
  }
 }
 // The two rotations of the product against the cup.
 if(c==dual(b))for(int a:E)for(int x:S){
  int m=D[b][a][x],n=D[c][x][a];
  const auto& M=T[0][pos(a,a)].m[x];
  for(int s=0;s<n;s++){
   req(M.n==m*n&&M.m==1);
   Wide P;
   for(int r=0;r<m;r++)P+=mul(z[a][b][x][r].bar(),M(r*n+s,0));
   bound3(P-mul(z[x][c][a][s],Num(R)),1);
  }
 }
 int a=dual(b);
 for(int y:S){
  const auto& M=T[y][pos(a,c)].m[0];
  for(int s=0;s<D[y][a][c];s++){
   req(M.n==1&&M.m==D[y][a][c]);
   bound3(mul(z[a][b][0][0],M(0,s).bar())-mul(z[a][y][c][s],Num(R)),2);
  }
 }
}
int main(int argc,char**argv){
 req(argc==3);replay(argv[1]);multiplication(argv[2]);
 for(int b:E)for(int c:E)testproduct(b,c);
 cout<<"A3";
 for(int i=0;i<3;i++)cout<<" "<<count3[i];
 cout<<"\n";
}
