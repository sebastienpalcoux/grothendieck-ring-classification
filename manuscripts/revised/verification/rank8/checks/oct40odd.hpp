#pragma once
#include "oct40lower.hpp"
namespace Odd {
// Projective residues of beta, modulo eight.
set<F> values;
void load(){
 for(F v:classes(2,8)){
   auto w=mul(piK,v,8);
   for(int k:{1,3,5,7})values.insert(residue(k*w,8));
 }
}

// eta_σ = i^m
struct Fourier {
    int i,m,h,d;
    array<F,2> Field{},Odd{};
    Fourier(int i):i(i){
       m=i==1?2:i>=4?1:0;
       h=i==2||i==3||i==5;
       if(i==3)m=2;
       d=i<2?1:i==4?4:8;
       int logs[5]={0,0,1,3,2};
       for(int k=0;k<8;k++){
          int t=indexK[k],r=(2*t)%5;
          if((t%2)==h&&(r||m==0)){
              int l=rem2(-m*logs[r],4);
              int f=0;
              if((t%2)==0){
                 int j=rem2(-3*t,8);
                 if(m==1) f=j==2?1:j==6?-1:0;
                 else f=j==0?2:j==4?-2:0;
                 f*=2;
              }else{
                 int j=rem2(-3*t,8);
                 f=m==1?(j<=3?1:-1):(j==1||j==7?1:-1);
              }
              if(!r)f*=-4;
              if(!k)f/=2;
              Field[l%2][k]=(l>=2?-f:f);
          }
          int l=rem2(-m*logs[1+k%4]+(k>=4&&h?2:0),4);
          Odd[l%2][k]=(l>=2?-1:1);
       }
    }
};
constexpr int mod=1<<13,dim=25;
using RowG=Row<dim>;
using MatrixG=Rows<dim>;
constexpr int Y=8,Bet=16,U=0,Cst=24;
void add(RowG& r,int i,F x,int a){for(int j=0;j<8;j++)r[i+j]+=a*x[j];}
F get(F a){F b{};for(int i=0;i<8;i++)b[i]=rem2(pairing(a,basis[i]),mod);return b;}
struct Global {
 int q,j,u;
 Basis A;
 MatrixG H;

 vector<Fourier>Z;
 Global(int q,int j,int u,Basis A):q(q),j(j),u(u),A(A){
   for(int i=0;i<6;i++)Z.emplace_back(i);
   RowG r{};
   add(r,U,Z[0].Odd[0],1);r[Cst]=1;H.push_back(r);
   for(int c:{Y,Bet}){
      r={};add(r,c,F{2,1},1);r[Cst]=-q;H.push_back(r);
   }
   for(F b:A)for(int g=0;g<8;g++){
      F a=act(g,b);
      r={};add(r,Bet,get(a),mod/q);H.push_back(r);
      r={};add(r,Y,get(a),mod/(2*q));add(r,Bet,get(prod(a,a)),-mod/(2*q));H.push_back(r);
   }
   H=echelon(H,mod);
 }
 RowG constraint(int i,int h,int co,int cp,int cy,int phase=0)const{
    RowG r{};auto& z=Z[i];
    add(r,U,z.Odd[h],co);
    add(r,Bet,z.Field[h],cp);
    int k=rem2(h+phase,4);
    add(r,Y,z.Field[k%2],k>=2?-cy:cy);
    return r;
 }
 using State=Row<17>;
 map<State,bool> cache;
 bool test(K c,K b,Ms a){

    State s{};
    for(int k=1;k<=4;k++){
       int x=a[2*k-1],y=a[2*k];
       int w=(x==0)+(y==0)*2;
       if(x+y==Q&&abs(c[k])*Q==x*q&&abs(b[k])*Q==2*y*q){
           w|=4;
           s[2*k]=c[k]<0?-1:c[k]>0?1:0;
           s[2*k+1]=b[k]<0?-1:b[k]>0?1:0;
       }
       s[9+k]=w;
    }
    s[0]=(a[0]==Q);
    s[1]=(a[0]==a[9]?1:a[0]==-2*a[9]?-1:0);
    if(cache.count(s))return cache.at(s);
    auto G=H;
    if(s[0]){
       G.push_back(constraint(1,0,4*q,0,1));
       if(s[1])G.push_back(constraint(1,0,s[1]>0?4*q:-4*q,s[1]>0?-1:-2,0));
    }
    for(int k=1;k<5;k++){
       int i=k+1;auto& z=Z[i];int w=s[9+k];
       for(int h=0;h<(i>=4?2:1);h++){
          if(w&1)G.push_back(constraint(i,h,0,1,0));
          if(w&2)G.push_back(constraint(i,h,0,0,1));
          if(w&4)G.push_back(constraint(i,h,8*q,-2*z.d*s[2*k],-z.d*s[2*k+1],z.m));
       }
    }
    auto T=echelon(G,mod);
    if(T[24][24]!=mod)return cache[s]=false;
    Rows<9> cut;
    for(int i=16;i<24;i++){
      Row<9> r{};
      for(int k=0;k<9;k++)r[k]=T[i][16+k];
      cut.push_back(r);
    }
    // rows on beta mod 8 are section intersection obtained by eliminating lifts
    // augment columns with 8 variants as beta = fixed + 8 times arbitrary
    Rows<17> TT;
    for(auto h:cut){
      Row<17> r{};
      for(int i=0;i<8;i++)r[i]=8*h[i];
      for(int i=0;i<9;i++)r[8+i]=h[i];
      TT.push_back(r);
    }
    auto E=echelon(TT,mod);
    for(F t:values){
       bool good=true;
       for(int i=8;i<17;i++){
          int v=E[i][16];for(int k=0;k<8;k++)v+=E[i][8+k]*t[k];
          if(v%mod){good=false;break;}
       }
       if(good)return cache[s]=true;
    }
    return cache[s]=false;
 }
};

}
