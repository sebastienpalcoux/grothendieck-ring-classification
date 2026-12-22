// Verify a4.txt together with the elementary constants supplied by a4.py.
// All entries are complex integer numerators at denominator q.
#include "verification.hpp"
#include <algorithm>
#include <array>
#include <cstdlib>
#include <iostream>
#include <vector>
using namespace std;
using L=long long;
using I128=__int128;
constexpr int n=7, X=7, k=6, m=n*k;
constexpr L q=1LL<<50, tol=1LL<<16; // allowed component error 2^-34
void require(bool b){if(!b){cerr<<"A4 check failed\n";exit(1);}}
struct Z {L x=0,y=0;};
Z operator+(Z a,Z b){return {a.x+b.x,a.y+b.y};}
Z operator-(Z a,Z b){return {a.x-b.x,a.y-b.y};}
Z operator-(Z a){return {-a.x,-a.y};}
Z bar(Z a){return {a.x,-a.y};}
Z operator*(Z a,Z b){
    return {L((I128(a.x)*b.x-I128(a.y)*b.y)/q),
            L((I128(a.x)*b.y+I128(a.y)*b.x)/q)};
}
constexpr Z one{q,0};
L bound(Z a){return max({a.x,a.y,-a.x,-a.y});}
Z root[7], C[k], B[7][k][k][k][k];
Z idim,isd,isn,isnd;
int mod(int x){return (x%7+7)%7;}
Z Q(int t){return root[mod(t)];}
Z A(int t){return Q(3*t*t);}
void read(L& x,L m=q){require(bool(cin>>x) && -m<=x && x<=m);}
void load(){
    for(auto& a:root){read(a.x);read(a.y);}
    for(int j=0;j<6;j+=2){read(C[j].x);read(C[j].y);C[j+1]=C[j];}
    read(idim.x);read(isd.x);read(isn.x);read(isnd.x);
    for(auto& M:B)
    for(int r=0;r<k;r++)for(int s=0;s<k;s++)
    for(int t=0;t<k;t++)for(int u=0;u<k;u++)
        if((r+s+t+u)%2==0){auto& z=M[r][s][t][u]; read(z.x,q/4);read(z.y,q/4);}
    cin>>ws; require(cin.eof());
}
struct channel{int a,I;};
vector<channel> fusion[8][8];
struct step{Z z; int a,I,J;};
using row=vector<step>;
struct matrix{
    vector<row> R,L;
    static int key(int a,int I,int J){return a<X?a:n+I*m+J;}
    row& operator()(int a,int I,int J,bool reverse=false){return (reverse?L:R)[key(a,I,J)];}
    void add(int a,int I,int J,int b,int P,int Q,Z z){
        R[key(a,I,J)].push_back({z,b,P,Q});
        L[key(b,P,Q)].push_back({z,a,I,J});
    }
} F[8][8][8][8];
void build(){
    for(int i=0;i<=X;i++)for(int j=0;j<=X;j++){
        if(i==X&&j==X){
            for(int a=0;a<X;a++)fusion[i][j].push_back({a,0});
            for(int t=0;t<m;t++)fusion[i][j].push_back({X,t});
        } else fusion[i][j].push_back({i==X||j==X?X:mod(i+j),0});
    }
    for(int i=0;i<=X;i++)for(int j=0;j<=X;j++)for(int h=0;h<=X;h++){
        for(auto [a,I]:fusion[i][j])for(auto [z,J]:fusion[a][h]){
            auto& M=F[i][j][h][z];
            M.R.resize(max(M.R.size(),size_t(1+M.key(a,I,J))));
        }
        for(auto [b,P]:fusion[j][h])for(auto [z,V]:fusion[i][b]){
            auto& M=F[i][j][h][z];
            M.L.resize(max(M.L.size(),size_t(1+M.key(b,P,V))));
        }
        for(auto [a,I]:fusion[i][j])for(auto [z,J]:fusion[a][h]){
            auto& M=F[i][j][h][z];
            int w=I/k,r=I%k,l=J/k,t=J%k;
            int count=(i==X)+(j==X)+(h==X);
            if(count<=1){
                int b=fusion[j][h][0].a;
                M.add(a,I,J,b,0,0,j==X?Q(-i*h):one);
            } else if(i<X){
                M.add(a,I,J,z==X?X:mod(z-i),J,0,Q(i*l));
            } else if(j<X){
                if(z<X) M.add(a,I,J,X,0,0,Q(-j*z));
                else M.add(a,I,J,X,0,mod(l-j)*k+t,one);
            } else if(h<X){
                if(z<X) M.add(a,I,J,X,0,0,one);
                else M.add(a,I,J,X,0,mod(w-h)*k+r,A(w)*bar(A(w-h)));
            } else if(z<X){
                for(int g=0;g<n;g++) M.add(a,I,J,X,g*k+r,0,Q((g+z)*w)*bar(A(g)*C[r])*isn);
            } else if(a<X){
                for(int b=0;b<n;b++)M.add(a,I,J,b,0,0,Q(a*b)*idim);
                for(int g=0;g<n;g++)for(int s=0;s<n;s++)for(int u=0;u<k;u++)
                    M.add(a,I,J,X,g*k+u,s*k+(u^1),Q((g-a)*s)*C[u]*isnd);
            } else {
                if(t==(r^1))M.add(a,I,J,mod(-w-l),0,0,A(l)*isd);
                for(int g=0;g<n;g++)for(int u=0;u<k;u++)for(int v=0;v<k;v++)
                    if((r+t+u+v)%2==0)
                        M.add(a,I,J,X,g*k+u,mod(w+l)*k+v,Q(g*(w+l))*A(l)*B[mod(g-l)][r][t][v][u]);
            }
        }
    }
}
L checks=0, pent=0, cub=0, maxerr=0;
void unitary(){
    for(auto& a:F)for(auto& b:a)for(auto& c:b)for(auto& M:c){
        for(int i=0;i<int(M.R.size());i++){
            auto& f=M.R[i]; if(f.empty())continue;
            require(f.size()<=301);
            vector<Z> v(M.R.size());
            for(auto &p:f)for(auto &h:M(p.a,p.I,p.J,true)){
                auto& e=v[M.key(h.a,h.I,h.J)]; e=e+p.z*bar(h.z);
            }
            v[i]=v[i]-one;
            for(auto z:v){require(bound(z)<=tol);maxerr=max(maxerr,bound(z));}
            checks++;
        }
    }
}
struct path{int a,b,I,J,K;};
constexpr int full=m*m*m,dim=full+2*n*m;
int pkey(int a,int b,int I,int J,int K){
    if(a==X&&b==X)return (I*m+J)*m+K;
    if(a<X&&b==X)return full+a*m+K;
    if(a==X&&b<X)return full+n*m+b*m+I;
    return dim+a*n+b;
}
vector<Z> v(dim+49);
vector<int> countv(dim+49);
vector<int> occupied;
int maxterms=0;
inline void accum(int a,int b,int I,int J,int K,Z z){
    int pos=pkey(a,b,I,J,K);
    if(countv[pos]++==0) occupied.push_back(pos);
    v[pos]=v[pos]+z;
}
void checkrow(int i,int j,int h,int l,int z,path p,bool rev=false){
    int a=p.a,b=p.b,I=p.I,J=p.J,K=p.K;
    if(!rev){
        for(auto& x:F[a][h][l][z](b,J,K))
            for(auto& y:F[i][j][x.a][z](a,I,x.J))
                accum(x.a,y.a,x.I,y.I,y.J,-(x.z*y.z));
        for(auto& x:F[i][j][h][b](a,I,J))
            for(auto& y:F[i][x.a][l][z](b,x.J,K)){
                Z xy=x.z*y.z;
                for(auto& w:F[j][h][l][y.a](x.a,x.I,y.I))
                    accum(w.a,y.a,w.I,w.J,y.J,xy*w.z);
            }
    } else {
        for(auto& x:F[i][j][a][z](b,J,K,true))
            for(auto& y:F[x.a][h][l][z](a,I,x.J,true))
                accum(x.a,y.a,x.I,y.I,y.J,-(x.z*y.z));
        for(auto& x:F[j][h][l][b](a,I,J,true))
            for(auto& y:F[i][x.a][l][z](b,x.J,K,true)){
                Z xy=x.z*y.z;
                for(auto& w:F[i][j][h][y.a](x.a,x.I,y.I,true))
                    accum(w.a,y.a,w.I,w.J,y.J,xy*w.z);
            }
    }
    for(int j:occupied){
        require(bound(v[j])<=tol && countv[j]<=310);
        maxerr=max(maxerr,bound(v[j]));
        maxterms=max(maxterms,countv[j]);pent++;
        v[j]={}; countv[j]=0;
    }
    occupied.clear();
}
void cubic(){
    for(int h=0;h<n;h++)for(int l=0;l<n;l++)
    for(int a=0;a<k;a++)for(int b=0;b<k;b++)for(int c=0;c<k;c++)
    for(int d=0;d<k;d++)for(int e=0;e<k;e++)for(int f=0;f<k;f++){
        Z z=(a==(b^1)&&c==f&&d==(e^1))?C[d]*idim*isn:Z{};
        for(int p=0;p<k;p++) z=z-Q(-h*l)*B[h][b][c][p][d]*B[l][a][p][f][e];
        if((a+b+c+d+e+f)%2==0){
            for(int g=0;g<n;g++){
                auto& G=B[g];auto& R=B[mod(l-g)][a][b];auto& H=B[mod(h-g)];
                Z x;
                for(int p=0;p<k;p++)for(int u=(a+b+p)%2;u<k;u+=2){
                    Z y;
                    for(int r=(u+c+f)%2;r<k;r+=2)y=y+G[u][c][f][r]*H[p][r][e][d];
                    x=x+R[u][p]*y;
                }
                z=z+A(g)*x;
            }
        }
        require(bound(z)<=tol);maxerr=max(maxerr,bound(z));cub++;
    }
}
int main(){
    load();build();unitary();
    for(int i=0;i<=X;i++)for(int j=0;j<=X;j++)for(int h=0;h<=X;h++)for(int l=0;l<=X;l++){
       bool four=i==X&&j==X&&h==X&&l==X;
       for(auto [a,I]:fusion[i][j])for(auto [b,J]:fusion[a][h])for(auto [z,K]:fusion[b][l]){
           if(four&&z==X&&a==X&&b==X)continue;
           checkrow(i,j,h,l,z,{a,b,I,J,K});
       }
    }
    for(auto [a,I]:fusion[X][X])for(auto [b,J]:fusion[X][a])for(auto [z,K]:fusion[X][b])
        if(z==X&&(a!=X||b!=X))checkrow(X,X,X,X,z,{a,b,I,J,K},true);
    cubic();
    cout<<"A4 "<<checks<<" "<<pent<<" "<<maxterms<<" "<<cub<<" "<<maxerr<<endl;
}
