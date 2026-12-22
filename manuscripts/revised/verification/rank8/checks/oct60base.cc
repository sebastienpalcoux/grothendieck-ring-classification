#ifndef OCT60_BASE_DEFINED
#define OCT60_BASE_DEFINED
#include "verification.hpp"
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <set>
#include <vector>
using namespace std;
using ll = int64_t;
template<int n> using Vec = array<int,n>;
using F = Vec<8>;
using Basis = array<F,8>;
constexpr int mod = 1<<16;
int rem(ll x, int m=mod) { return int(x & (m-1)); }
int invodd(int x) {
    assert(x&1);
    int a = 1;
    for (int i=0; i<5; ++i) a=rem(ll(a)*(2-ll(a)*x));
    return a;
}

// Power basis for x = 2 cos(pi/30).
F mon(int i, int n=1) { F a{}; a[i]=n; return a; }
const F one=mon(0);
F operator+(F a, const F& b) {
    for (int j=0;j<8;j++) a[j]=rem(a[j]+b[j]);
    return a;
}
F operator-(F a, const F& b) {
    for (int j=0;j<8;j++) a[j]=rem(a[j]-b[j]);
    return a;
}
F operator*(int n, F a) {
    for (int& x:a) x=rem(ll(x)*n);
    return a;
}
F operator*(const F& a,const F& b) {
    ll v[15]={};
    for (int i=0;i<8;i++) if (a[i])
        for (int j=0;j<8;j++) v[i+j]+=ll(a[i])*b[j];
    constexpr F f={-1,0,8,0,-14,0,7,0};
    for (int i=14;i>=8;--i) {
        int t=rem(v[i]);
        for (int j=0;j<8;j++) v[i-8+j]+=ll(t)*f[j];
    }
    F w{};
    for(int i=0;i<8;i++) w[i]=rem(v[i]);
    return w;
}
F powr(F a,int n) {
    F w=one;
    for (;n;n/=2,a=a*a) if(n&1) w=w*a;
    return w;
}
F normed(F a) { return invodd(a[0])*a; }
F expand(const F& a,const Basis& B) {
    F w{};
    for(int j=0;j<8;j++) w=w+a[j]*B[j];
    return w;
}
int dot(const F& a,const F& b) {
    ll w=0;
    for(int j=0;j<8;j++) w+=ll(a[j])*b[j];
    return rem(w);
}
// Row reduction over Z_2 modulo 2^l. Certificate rows may follow the pivots.
template<size_t n> using Rows=vector<array<int,n>>;
template<size_t n> void echelon(Rows<n>& a,int pivots,int m) {
    for(auto& row:a) for(int& x:row) x=rem(x,m);
    for(int j=0;j<pivots;j++) {
        int l=-1,d=m;
        for(int i=j;i<int(a.size());i++) {
            int x=a[i][j];
            if(x && (x&-x)<d) {l=i;d=x&-x;}
        }
        assert(l>=0);
        swap(a[l],a[j]); int inv=invodd(a[j][j]/d);
        for(size_t k=j;k<n;k++) a[j][k]=rem(ll(a[j][k])*inv,m);
        for(int i=0;i<int(a.size());i++) if(i!=j) {
            int q=a[i][j]/d;
            if(q) for(size_t k=j;k<n;k++) a[i][k]=rem(a[i][k]-ll(q)*a[j][k],m);
        }
    }
}
Basis hnf(vector<F> a) {
    echelon(a,8,1024);
    Basis B; copy_n(a.begin(),8,B.begin());
    return B;
}
int index2(const Basis& H) {
    int n=0;
    for(int i=0;i<8;i++) for(int x=H[i][i];x>1;x/=2) n++;
    return n;
}
bool contains(const Basis& H,F v) {
    for(int j=0;j<8;j++) {
        if(v[j]%H[j][j]) return false;
        v=v-(v[j]/H[j][j])*H[j];
    }
    return true;
}
Basis G[8];
const F x=mon(1),s={0,5,0,-5,0,1},pi=one+s,phi={-2,0,9,0,-6,0,1};
F tr={8,0,14,0,42,0,146,0};
Basis fu;
map<int,F> U;
vector<F> lifts[10];
F residue(F a){
 a=a*a;
 for(int& c:a)c&=1;
 return a;
}
F inverse(F a){
 F b=powr(a,29);
 for(int i=0;i<4;i++)b=b*(2*one-a*b);
 assert(b*a==one);
 return b;
}
F generator;
void setup(){
 F c[60];c[0]=2*one;c[1]=x;
 for(int i=2;i<60;i++)c[i]=x*c[i-1]-c[i-2];
 const F ex={1,31,37,7,49,19,13,43};
 for(int i=0;i<8;i++)for(int j=0;j<8;j++)G[i][j]=powr(c[ex[i]],j);
 // The final generator is Y^2, not a square of a global unit.
 fu[7]=phi+2*one;
 for(int h=0; h<8; h++){
    F& v=fu[h];
    F a=h<7 ? v*v : v;
    if(residue(powr(a,5))!=one&&residue(powr(a,3))!=one)generator=a;
    v=normed(powr(a,15));
 }
 assert(generator!=F{});
 for(int i=1;i<10;i++){
    // Projective kernel at precision i. Pivot generators are
    // replaced by their squares, retaining all higher digits.
    auto& z=lifts[i];z.push_back(one);
    for(int j=1;j<8;j++){
       F a{};
       for(auto v:fu)if((v[j]>>i)&1){a=v;break;}
       if(a==F{})continue;
       int m=z.size();
       for(int k=0;k<m;k++)z.push_back(z[k]*a);
       for(F& v:fu)if((v[j]>>i)&1)v=normed(v*a);
    }
 }
}
Basis generated(Basis B,int w,int f) {
 vector<F> a(B.begin(),B.end());

 if(f==2)a.push_back(phi);
 F k=powr(pi,w);
 for(int j=0;j<8;j++)a.push_back(k*mon(j));
 B=hnf(a);
 while(true){
   a.assign(B.begin(),B.end());
   for(int i=1;i<8;i++)for(int j=i;j<8;j++)a.push_back(B[i]*B[j]);
   Basis H=hnf(a);
   if(H==B)return H;
   B=H;
 }
}
int deg(F a){
 F b=residue(a);if(b==one||b==F{})return 1;
 return residue(b*b*b*b-b)==F{}?2:4;
}
int degree(const Basis& H){
 int d=1;for(F a:H)d=max(d,deg(a));return d;
}
int pairing(F a,F b){return dot(a*b,tr);}
bool test(const Basis& H,const F& q,int den) {
 for(auto v:H)if(rem(pairing(q,v),den))return false;
 return true;
}
map<Basis,set<int>> orders;
void enlarge(const Basis& H,const vector<F>& V,int i,int n,int f,int target) {
 int len=index2(H)-target,m=2<<n;
 assert(f==1||len==0);
 if(!len){orders[H].insert(i);return;}
 map<Basis,vector<F>> cur{{H,V}};
 while(len--){
   map<Basis,vector<F>> next;
   for(auto& [B,T]:cur){
      vector<F> A;
      for(int j=1;j<8;j++){
        F v=B[j];if(residue(v)==one)v=v-one;
        A.push_back(v);
      }
      for(int mask=2;mask<256;mask+=2){
        F v{};
        for(int j=1;j<8;j++)if((mask>>j)&1)v=v+B[j];
        if(any_of(v.begin(),v.end(),[](int t){return t&1;}))continue;
        for(int& t:v)t/=2;
        if(deg(v)!=1)continue;
        if(residue(v)==one)v=v-one;
        if(!contains(B,v*v))continue;
        bool ok=true;for(F w:A)if(!contains(B,w*v)){ok=false;break;}
        if(!ok)continue;
        vector<F> P(B.begin(),B.end());P.push_back(v);
        Basis C=hnf(P);
        if(next.count(C))continue;
        vector<F> W;
        for(F q:T)if(!rem(pairing(v,q),m))W.push_back(q);
        if(!W.empty())next[C]=move(W);
      }
   }
   cur.swap(next);

 }
 for(auto& [B,T]:cur)orders[B].insert(i);
}
void solve(int i,int r,int f){
 int j=i/256%2;
 F z=U.at(i);
 while(residue(z)!=one)z=z*generator;
 z=z*powr(generator,r);
 vector<F> next{z};
 for(int n=0;!next.empty();n++){
    assert(n<=6);
    int m=1<<(n+1),w=2*n-j,h=2*w;

    vector<F> live;
    map<Basis,vector<F>> table;

    for(auto a:next)for(auto v:(n<=1?vector<F>{one}:lifts[n-1])) {
      F u=a*v,inv=inverse(u),q=j?pi*u:u;
      if(rem(dot(q,tr),m))continue;
      Basis B;
      bool ok=true,ext=true;
      for(int g=0;g<8;g++){
          B[g]=expand(u,G[g])*inv;
          if(j&&g%2)B[g]=B[g]*(s-2*one);
          F y=expand(q,G[g]); assert(q*B[g]==y);
          for(int k=0;k<=g;k++){
             F a=y*B[k];
             if(rem(dot(a,tr),m)){ok=false;break;}
             if(n>0&&ext&&rem(dot(a-q,tr),2*m)){
                static const F iv={0,1,6,7,4,5,2,3};
                F d=expand(a,G[iv[g]])+expand(a,G[iv[k]])-a-q;
                if(all_of(d.begin(),d.end(),[](int c){return !(c&1);}))ext=false;
             }
          }
          if(!ok)break;
      }
      if(!ok)continue;

      // A nonzero next digit with vanishing derivative
      // in one of the trace differences excludes every lift.
      if(ext)live.push_back(u);
      if(w<0)continue;
      Basis H=generated(B,w,f);
      int t=index2(H);
      if(t<h||!test(H,q,m)||degree(H)!=f)continue;
      table[H].push_back(q);

    }
    for(auto& [H,V]:table)enlarge(H,V,i,n,f,h);
    next.swap(live);
 }
}
#ifndef OCT60_EXTRA
int main(){
 for(int i=0;i<7;i++)for(int &t:fu[i])cin>>t;
 for(int k=0;k<10;k++){
    int i;
    cin>>i;
    for(int &t:U[i])cin>>t;
 }
 assert(cin&&U.size()==10);
 setup();
 for(auto [i,u]:U){
    solve(i,0,1);
    if(i<600)for(int r:{0,5,10})solve(i,r,2);
 }
 map<int,int> counts;
 for(auto& [H,M]:orders){
    int h=index2(H);
    if(h<=6){
       F t=2*phi-one;
       assert(contains(H,s)&&contains(H,t)&&contains(H,t*s));
       if(h==6)assert(*M.begin()>600);
    }
    counts[h]++;
 }
 cout<<orders.size()<<"\n";
 for(auto [h,n]:counts)cout<<h<<" "<<n<<"\n";
}
#endif
#endif // OCT60_BASE_DEFINED
