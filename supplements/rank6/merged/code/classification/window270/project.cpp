// Exhaust Perron intervals for a six-simple symmetric fusion matrix.
#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <set>
using namespace std;
using Row=array<int,6>;
using Matrix=array<Row,6>;
using Key=array<int,15>;
constexpr int Q=128;
int cap,mode,upper_m;
bool dual_case(){return mode>=2;}
const array<int,10> lefts={1,1,1,1,2,2,2,3,3,4};
const array<int,10> rights={1,2,3,4,2,3,4,3,4,4};
set<Key> found;
int div_up(int v,int den){ return (v+den-1)/den; }
bool possible(const Matrix& M,const Row& outer_lo,const Row& outer_hi){
 Row lo=outer_lo,hi=outer_hi;
 for(int i=0;i<6;i++){lo[i]*=Q;hi[i]*=Q;}
 for(int iteration=0;iteration<24;iteration++){
  long long lower_mass=0;
  for(int i=0;i<6;i++){
   if(lo[i]>hi[i])return false;
   lower_mass+=lo[i]*lo[i];
  }
  if(lower_mass>cap*Q*Q)return false;
  for(int n=0;n<10;n++){
   int i=lefts[n],j=rights[n];
   if(lo[5]*M[i][j]*Q+(i==j && !dual_case())*Q*Q>hi[i]*hi[j])return false;
  }
  Row next_lo=lo,next_hi=hi;
  for(int i=0;i<6;i++){
   int low_sum=0,high_sum=0;
   for(int j=0;j<5;j++){low_sum+=M[i][j]*lo[j];high_sum+=M[i][j]*hi[j];}
   next_lo[i]=max(lo[i],M[i][5]*Q+low_sum*Q/hi[5]);
   next_hi[i]=min(hi[i],M[i][5]*Q+div_up(high_sum*Q,lo[5]));
  }
  if(dual_case()){
   next_lo[4]=next_lo[5]=max(next_lo[4],next_lo[5]);
   next_hi[4]=next_hi[5]=min(next_hi[4],next_hi[5]);
  }
  if(lo==next_lo && hi==next_hi)break;
  lo=next_lo;hi=next_hi;
 }
 return true;
}
void store_matrix(const Matrix& M){
 // The chosen simple generates; for a dual pair its adjoint powers connect the graph.
 array<bool,6> reach={true,false,false,false,false,false};
 for(int r=0;r<6;r++)for(int i=0;i<6;i++)if(reach[i])for(int j=0;j<6;j++)if(M[i][j])reach[j]=true;
 if(!all_of(reach.begin(),reach.end(),[](bool x){return x;}))return;
 if(dual_case()){
  Matrix square{};
  for(int i=0;i<6;i++)for(int j=0;j<6;j++)for(int k=0;k<6;k++)square[i][j]+=M[i][k]*M[k][j];
  Row dual={0,1,2,3,5,4};bool normal=false;
  do{
   bool ok=true;
   for(int i=0;i<6;i++){
    if(dual[dual[i]]!=i)ok=false;
    for(int j=0;j<6;j++)if(square[dual[i]][dual[j]]!=square[i][j])ok=false;
   }
   if(ok)normal=true;
  }while(next_permutation(dual.begin()+1,dual.begin()+4));
  if(!normal)return;
 }
 Key least;least.fill(100);
 Row perm={0,1,2,3,4,5};
 do{
  Key k;k[0]=M[5][5];
  for(int i=1;i<5;i++)k[i]=M[5][perm[i]];
  for(int n=0;n<10;n++)k[5+n]=M[perm[lefts[n]]][perm[rights[n]]];
  least=min(least,k);
 }while(next_permutation(perm.begin()+1,perm.begin()+5));
 found.insert(least);
}
void choose_s(Matrix& M,const Row& lo,const Row& hi,int i,int low_sum,int high_sum){
 const int m=M[5][5];
 if(low_sum>hi[5]*(hi[5]-m))return;
 if(i==5){
  if(high_sum>=lo[5]*(lo[5]-m) && possible(M,lo,hi))store_matrix(M);
  return;
 }
 int a=0,b=0;for(int j=0;j<5;j++){a+=M[i][j]*lo[j];b+=M[i][j]*hi[j];}
 int lower=max(0,lo[i]-b/lo[5]),upper=min(upper_m,hi[i]-div_up(a,hi[5]));
 if(mode==1 && i==4)lower=max(lower,10);
 for(int k=lower;k<=upper;k++){
  M[i][5]=M[5][i]=k;
  choose_s(M,lo,hi,i+1,low_sum+k*lo[i],high_sum+k*hi[i]);
 }
}
void choose_a(Matrix& M,const Row& lo,const Row& hi,int n,bool has_edge){
 if(n==10){if(has_edge)choose_s(M,lo,hi,1,1,1);return;}
 int i=lefts[n],j=rights[n];
 const int upper=min(upper_m,(hi[i]*hi[j]-(i==j && !dual_case()))/lo[5]);
 const int lower=(mode==2 && i==4 && j==4)?10:0;
 for(int k=lower;k<=upper;k++){
  M[i][j]=M[j][i]=k;choose_a(M,lo,hi,n+1,has_edge || k>0);
 }
}
void choose_dims(Matrix& M,Row& lo,Row& hi,int i,int left){
 if(i==5){choose_a(M,lo,hi,0,false);return;}
 int lower=lo[i-1], upper=upper_m*2;
 if(i==4 && mode>0)lower=max(lower,10);
 if(i==4 && dual_case()){lower=max(lower,lo[5]);upper=lo[5];}
 for(int k=lower;k<=upper && (5-i)*k*k<=left;k++){
  lo[i]=k;hi[i]=k+1;
  choose_dims(M,lo,hi,i+1,left-k*k);
 }
}
int main(int argc,char**argv){
 if(argc!=3)return 2;
 cap=stoi(argv[1]);mode=stoi(argv[2]);
 if(cap<215||cap>=300||mode<0||mode>3)return 2;
 upper_m=10;while((upper_m+1)*(upper_m+1)+3*(upper_m+1)+20<cap)upper_m++;
 for(int m=(mode==0||mode==3?10:0);m<=upper_m;m++){
  Matrix M{};M[5][5]=m;M[0][5]=M[5][0]=1;
  for(int d=max(10,m);d*d+(mode==0?d+8:104)<=cap;d++){
   Row lo={1,0,0,0,0,d};Row hi={1,0,0,0,0,d+1};
   choose_dims(M,lo,hi,1,cap-d*d-1);
  }
 }
 for(const auto& k:found){for(int v:k)cout<<v<<' ';cout<<'\n';}
}
