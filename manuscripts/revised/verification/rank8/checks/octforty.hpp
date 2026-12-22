#pragma once
// Dyadic arithmetic for conductor forty. Denominator exponent at most eight.
#ifdef NDEBUG
#error "This verifier uses assertions."
#endif
#include "verification.hpp"
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <numeric>
#include <optional>
#include <functional>
#include <cstdlib>
#include <set>
#include <tuple>
#include <vector>
using namespace std;
using ll=int64_t;
using F=array<int,8>;
using Basis=array<F,8>;
constexpr int precision=512;
int rem2(ll x, int m){return int(uint64_t(x)&(m-1));}
int invodd(int a,int m){
    assert(a%2);
    int x=1;
    for(int n=1;n<m;n*=2)x=rem2(ll(x)*(2-rem2(ll(a)*x,m)),m);
    return x;
}
int lowbit(int x){return x&-x;}
int ord2(int x){assert(x>0);int l=0;while(!(x&1)){x>>=1;l++;}return l;}
F one={1},x={0,0,1},phi={0,1},piK={0,0,0,0,1},r5={0,0,0,0,0,0,0,-1};
Basis basis;
array<Basis,8> table,autom;
F operator+(F a,F b){for(int j=0;j<8;j++)a[j]+=b[j];return a;}
F operator-(F a,F b){for(int j=0;j<8;j++)a[j]-=b[j];return a;}
F operator*(int k,F a){for(int& u:a)u*=k;return a;}
F residue(F a,int m){for(int& u:a)u=rem2(u,m);return a;}
F prod(F a,F b){
    F h{};
    for(int i=0;i<8;i++)if(a[i])
        for(int j=0;j<8;j++)if(b[j])h=h+(a[i]*b[j])*table[i][j];
    return h;
}
F mul(F a,F b,int m=precision){return residue(prod(a,b),m);}
F power(F a,int n,int m=precision){
    F v=one;
    for(;n;n/=2,a=mul(a,a,m))if(n%2)v=mul(v,a,m);
    return v;
}
F act(int g,F a){
    F v{};
    for(int i=0;i<8;i++)v=v+a[i]*autom[g][i];
    return v;
}

int tr(F a){return 2*a[0]+a[1];} // trace divided by 4
int pairing(F a,F b){return tr(prod(a,b));}
F half(F a){for(int& n:a){assert(n%2==0);n/=2;}return a;}
int plusG(int x,int y){return ((x^y)&4)+((x+y)&3);}
int negG(int x){return x%2?x^2:x;}
int indexK[]={0,4,1,3,5,7,2,6};
int exponentK[]={1,17,9,33,21,37,29,13};
F traceK(int n){
    n=abs(n)%40;
    if(n>20)n=40-n;
    if(n>10)return (-1)*traceK(20-n);
    if(n==10)return {};
    if(n==9)return basis[3]+basis[4]-basis[2]-basis[5];
    if(n==8)return phi-one;
    if(n==0)return 2*one;
    for(int j=1;j<8;j++)if(indexK[j]==n)return basis[j];
    assert(false);return {};
}
int modpi(F a){
    return ((a[0]+a[3]+a[5]+a[6])&1)+2*((a[1]+a[2]+a[3]+a[5]+a[6]+a[7])&1);
}
bool scalar(F a){return modpi(a)<2;}
void prepare(){
    for(int i=0;i<8;i++)basis[i][i]=1;
    for(int i=0;i<8;i++)for(int j=0;j<8;j++){
        int a=indexK[i],b=indexK[j];
        table[i][j]=!i?basis[j]:!j?basis[i]:traceK(a+b)+traceK(a-b);
        autom[i][j]=j?traceK(b*exponentK[i]):one;
    }
    for(int g=0;g<8;g++)for(int h=0;h<8;h++)for(F a:basis){
        assert(act(h,act(g,a))==act(plusG(g,h),a));
        assert(act(h,prod(basis[g],a))==prod(act(h,basis[g]),act(h,a)));
        assert(modpi(a)!=0||modpi(act(h,a))==0);
    }
    assert(prod(piK,piK)==2*one);
    for(F a:basis)for(F b:basis){
        int i=modpi(a),j=modpi(b);
        int c=(i%2)*(j%2)+(i/2)*(j/2);
        int d=(i/2)*(j%2)+(i%2)*(j/2)+(i/2)*(j/2);
        assert(modpi(prod(a,b))==(c%2+2*(d%2)));
    }
}
// Local submodules containing q times the maximal order.
struct Lattice {
    int q;
    Basis a{};
    explicit Lattice(int q):q(q){for(int i=0;i<8;i++)a[i][i]=q;}
    bool contains(F v)const{
        for(int j=0;j<8;j++){
            int c=rem2(v[j],q),d=a[j][j];
            if(c%d)return false;
            if(c)for(int l=j+1;l<8;l++)v[l]-=c/d*a[j][l];
        }
        return true;
    }
    void normalize(){
        for(int j=1;j<8;j++)for(int i=0;i<j;i++){
            int c=a[i][j]/a[j][j];
            if(c)for(int h=j;h<8;h++)a[i][h]=rem2(a[i][h]-c*a[j][h],q);
        }
    }
    bool add(F v){
        bool changed=false;
        v=residue(v,q);
        for(int j=0;j<8;j++){
            int f=v[j];if(!f)continue;
            int d=a[j][j],l=lowbit(f);
            if(l<d){
                changed=true;
                int u=invodd(f/l,q);
                F t=residue(u*v,q);
                v=residue(a[j]-(d/l)*t,q);
                a[j]=t;
            }else v=residue(v-(f/d)*a[j],q);
        }
        if(changed)normalize();
        return changed;
    }
    int length()const{
        int n=0;
        for(int j=0;j<8;j++)n+=ord2(a[j][j]);
        return n;
    }
};
template<size_t n>using Row=array<int,n>;
template<size_t n>using Rows=vector<Row<n>>;
// A generating set for the row span modulo m in triangular form.
template<size_t n> Rows<n> echelon(Rows<n> W,int m){
    Rows<n> R(n);
    int i=0;
    for(int j=0;j<int(n);j++){
        int u=m,b=-1;
        for(int l=i;l<int(W.size());l++){
            int d=lowbit(rem2(W[l][j],m));
            if(d&&d<u){u=d;b=l;}
        }
        if(b<0){R[j][j]=m;continue;}
        swap(W[i],W[b]);
        auto& t=R[j];
        int r=invodd(rem2(W[i][j],m)/u,m);
        for(int l=j;l<int(n);l++)t[l]=rem2(ll(r)*W[i][l],m);
        assert(t[j]==u);
        ++i;
        for(int a=i;a<int(W.size());a++){
            int s=rem2(W[a][j],m)/u;
            if(s)for(int l=j;l<int(n);l++)W[a][l]=rem2(W[a][l]-ll(s)*t[l],m);
        }
        if(u>1){
            Row<n> z{};
            for(int l=j+1;l<int(n);l++)z[l]=rem2(ll(m/u)*t[l],m);
            W.push_back(z);
        }
    }
    return R;
}
int isqrt(ll n){
    assert(n>=0);
    ll y=0;
    for(ll d=1ll<<30;d;d/=2)if((y+d)*(y+d)<=n)y+=d;
    return int(y);
}
int ceilroot(ll n){int u=isqrt(n);return ll(u)*u==n?u:u+1;}

constexpr array<F,8> gen={{
    {-1}, {0,-1}, {0,0,-1}, {0,0,0,-1},
    {0,1,1,0,0,1}, {-1,0,0,0,-1}, {-1,1,-1,1,1,-1}, {0,-1,0,0,-1}
}};
F rho={0,1,1,0,0,1,1};
int signmask(F a){
    // lower bounds for 10^6 T_i, 1<=i<8
    int val[]={1000000,1618033,1975376,1782013,1414213,907980,1902113,1175570};
    int m=0;
    for(int g=0;g<8;g++){
        F t=act(g,a);ll u=0,err=0;
        for(int i=0;i<8;i++)u+=ll(t[i])*val[i],err+=abs(t[i]);
        assert(abs(u)>err);
        if(u<0)m+=1<<g;
    }
    return m;
}
void verifygens(){
    for(int j=0;j<10;j++){
        F n=one,a=j<8?gen[j]:j==8?rho:r5;
        for(int g=0;g<8;g++)n=prod(n,act(g,a));
        assert(n==(j==8?-4:j==9?25:1)*one);
    }
    assert(prod(rho,F{1,0,0,0,-1,0,1,-1})==2*one);
    // Reduction using T_1 at eight degree-one primes.
    int P[][2]={{41,5},{41,9},{41,13},{41,15},{41,26},{79,8},{79,14},{79,60}};
    set<int> masks={0};
    for(auto& row:P){
        int p=row[0],x=row[1];
        int t[9]={2,x};
        for(int j=2;j<=8;j++)t[j]=(t[j-1]*x-t[j-2])%p;
        assert((t[8]-t[4]+1)%p==0);
        int m=0;
        for(int i=0;i<8;i++){
            int v=gen[i][0];
            for(int k=1;k<8;k++)v+=gen[i][k]*t[indexK[k]];
            int y=1;
            for(int j=0;j<p/2;j++)y=y*(p+(v%p))%p;
            assert(y==1||y==p-1);
            if(y!=1)m+=1<<i;
        }
        auto o=masks;
        for(int old:o)masks.insert(old^m);
    }
    assert(masks.size()==256);
}
F normal(F w,int q){
    for(int x:w)if(x%2)return residue(invodd(x,q)*w,q);
    assert(false);return {};
}
struct Data {
    int j,q;
    F factor;
    Basis ratios;
    Data(int j,int q):j(j),q(q),factor(j?piK:one){for(int g=0;g<8;g++)ratios[g]=(j&&g>=4?-1:1)*one;}
    Basis translates(F w)const{
        Basis T;
        for(int g=0;g<8;g++)T[g]=mul(residue(act(g,w),q),ratios[g],q);
        return T;
    }
    bool moments(F w)const{
        F b=mul(w,factor,q);
        if(tr(b)%q)return false;
        F inv=power(w,6*q-1,q);
        auto V=translates(w);
        for(int g=1;g<8;g++){
            F h=mul(V[g],inv,q);
            for(int l=g;l<8;l++)if(pairing(h,residue(act(l,b),q))%q)return false;
        }
        return true;
    }
    Basis key(F w)const{
        Lattice L(q);
        for(F a:translates(w))L.add(a);
        return L.a;
    }
};
set<F> units(int q){
    set<F> H={one};
    for(int i=1;i<8;i++){
        F v=normal(power(gen[i],6,q),q);
        while(!H.count(v)){
            auto old=H;
            for(F a:old)H.insert(normal(mul(a,v,q),q));
            v=normal(mul(v,v,q),q);
        }
    }
    return H;
}

set<F> classes(int j,int q){
    set<F> W;
    int sig[8];for(int k=0;k<8;k++)sig[k]=signmask(gen[k]);
    auto H=units(q);
    int n=0;
    Data d(j,q);
    for(int k=0;k<4;k++)for(int m=0;m<256;m++){
        F a=power(r5,k,q);
        int s=(j&1?signmask(rho):0)^(j&2?signmask(piK):0)^(k&1?signmask(r5):0);
        for(int i=0;i<8;i++)if(m>>i&1){
            s^=sig[i];a=mul(a,gen[i],q);
        }
        if(s)continue;
        n++;
        F v=power(a,33,q);
        assert(modpi(v)==1);
        for(F h:H){
            F w=normal(mul(h,v,q),q);
            if(d.moments(w)){
                if(j==0&&q==16)assert(k%2==0&&m==0);
                W.insert(w);
            }
        }
    }
    if(j&1)assert(!n);
    else assert(n==8);
    return W;
}
vector<F> reduce(const set<F>& W,Data d){
    set<Basis> keys;
    vector<F> out;
    for(F w:W)if(keys.insert(d.key(w)).second)out.push_back(w);
    return out;
}
vector<F> lift(const vector<F>& W,Data d){
    set<Basis> keys;
    vector<F> out;
    for(F w:W){
        int i=0;while(w[i]%2==0)i++;
        assert(w[i]==1);
        for(int mask=0;mask<256;mask++)if(!(mask>>i&1)){
            F u=w;
            for(int k=0;k<8;k++)if(mask>>k&1)u[k]+=d.q/2;
            if(d.moments(u)&&keys.insert(d.key(u)).second)out.push_back(u);
        }
    }
    return out;
}

struct Extensions {
    int q,h;
    F r;
    set<Basis> seen;
    set<Basis>& result;
    Extensions(int q,int h,F r,set<Basis>& R):q(q),h(h),r(r),result(R){}
    int form(F a,F b)const{return pairing(mul(r,a,4*q),b);}
    void visit(const Lattice& L,int length){
        if(length==h){result.insert(L.a);return;}
        if(!seen.insert(L.a).second)return;
        array<int,8> mask{};
        for(int i=0;i<8;i++)for(int j=0;j<8;j++){
            int z=form(L.a[i],L.a[j]);
            assert(z%q==0);
            if(L.a[i][j]&1)mask[i]|=1<<j;
            if((z/q)%2)mask[i]|=1<<(8+j);
        }
        int syndrome=0;
        for(int t=1;t<256;t++){
            syndrome^=mask[ord2(t)];
            if(syndrome)continue;
            F v{};int g=t^(t>>1);
            for(int i=0;i<8;i++)if(g>>i&1)v=v+L.a[i];
            v=half(v);
            if(!scalar(v)||form(v,v)%q)continue;
            Lattice K=L;
            assert(K.add(v)&&K.length()==length-1);
            if(!K.contains(mul(v,v,q)))continue;
            bool ok=true;
            for(F a:L.a)if(!K.contains(mul(v,a,q))){ok=false;break;}
            if(ok)visit(K,length-1);
        }
    }

    void generate(Lattice L,int j,F w){
        Data d(j,q);
        F inv=power(w,6*q-1,q);
        for(F u:d.translates(w))L.add(mul(u,inv,q));
        bool change=true;
        while(change){
            change=false;
            for(F a:Basis(L.a)){
                if(!scalar(a))return;
                for(F b:Basis(L.a)){
                    if(form(a,b)%q)return;
                    change|=L.add(mul(a,b,q));
                }
            }
        }
        assert(L.length()>=h);
        visit(L,L.length());
    }
};

set<Basis> orders(int j,int e){
    int h=4*e-j,q=1<<e;
    Lattice L(q);
    for(F a:basis)L.add(mul(a,power(rho,h,q),q));
    set<Basis> out;
    auto W=reduce(classes(j,min(q,16)),Data(j,min(q,16)));
    if(q==32)W=lift(W,Data(j,q));
    for(F w:W){
        F r=mul(j?piK:one,w,q);
        Extensions(q,h,r,out).generate(L,j,w);
    }
    cout<<"orders j,e="<<j<<","<<e<<" "<<W.size()<<" "<<out.size()<<endl;
    return out;
}
using Sign=tuple<int,int,int>; // subgroup, negative mask, 1 per coset
vector<Sign> signs;
void getsigns(){
  for(int m=1;m<256;m+=2){
    int c=0; bool yes=true;
    for(int i=0;i<8;i++){
      int n=0;for(int j=0;j<8;j++)if(m>>j&1)n|=1<<plusG(i,j);
      if((m>>i&1)&&m!=n)yes=false;
      if((n&c)==0)c|=1<<i;
    }
    if(!yes)continue;
    for(int t=0;t<256;t+=2)if((t&m)==t){
      yes=true;
      for(int i=0;i<8;i++)if(m>>i&1)for(int j=0;j<8;j++)if(m>>j&1)
          if(((t>>i)^(t>>j)^(t>>plusG(i,j)))&1)yes=false;
      if(yes)signs.emplace_back(m,t,c);
    }
  }
}
using Masks=set<int>;
map<F,Masks> classes0(int q){
 auto S=units(q);
 map<F,Masks> out;
 for(int k=0;k<4;k++)for(int m=0;m<256;m+=2){
    F a=power(r5,k,q);
    int t=(k&1)?signmask(r5):0;
    for(int i=0;i<8;i++)if(m>>i&1){t^=signmask(gen[i]);a=mul(a,gen[i],q);}
    a=power(a,33,q);
    for(F z:S)out[normal(mul(z,a,q),q)].insert(t&1?t^255:t);
 }
 return out;
}
F proj(F u,int q){
 return normal(power(u,33,q),q);
}
map<F,Masks> masks;
int sig(F x,int k){
   static F inv=power(half(power(rho,4,16)),47,8);
   assert(k<4);
   auto y=mul(x,mul(power(rho,4-k,8),inv,8),8);
   y=half(y);
   int r=*masks.at(proj(y,4)).begin();
   if(k%2)r^=signmask(rho);
   return r&1?r^255:r;
}
bool pattern(int m0,int t,int s){
 if(!s)return false;
 for(int j=0;j<8;j++)if(m0>>j&1)
    for(int i=0;i<8;i++)
       if(((t>>j)^(s>>i)^(s>>plusG(i,j)))&1)return false;
 return true;
}
