#include "verification.hpp"
#include <gmpxx.h>
#include <cassert>
#include <iostream>
#include <vector>
#include <map>
#include <algorithm>
using namespace std;
using Z=mpz_class;
int bits(const Z& n){return mpz_sizeinbase(n.get_mpz_t(),2);}
Z gcdz(const Z& a,const Z& b){Z c;mpz_gcd(c.get_mpz_t(),a.get_mpz_t(),b.get_mpz_t());return c;}
struct Pair{Z a,b;};
struct Tab{
 int d,m;
 vector<Pair> tab;
 void gen(int e,int h,int A,int B,int T,int U,const Z& H){
    d=e;m=h;
    Z a=A,b=B;
    while(a<=H){
        tab.push_back({a,b});
        assert(a*a-d*b*b==4*m);
        Z x=(a*T+d*b*U)/2;
        b=(a*U+b*T)/2;
        a=x;
    }
 }
};
Z prods(const vector<Pair>& t,int i,int j) {
 if (j-i==1) return t[i].b;
 int m=(i+j)/2;
 return prods(t,i,m)*prods(t,m,j);
}
// At a leaf indexed by (a,b), reduce the product for the other
// conductors modulo b, and return its greatest common divisor with b.
struct Tree{
 const vector<Pair>& t;
 vector<Z> z,res;
 Tree(const vector<Pair>&r):t(r),z(4*t.size()),res(t.size()) {fill(1,0,t.size());}
 void fill(int k,int i,int j){
    if(j-i==1){z[k]=t[i].b;return;}
    int m=(i+j)/2;
    fill(2*k,i,m);fill(2*k+1,m,j);
    z[k]=z[2*k]*z[2*k+1];
 }
 void split(int k,int i,int j,const Z& v){
    if(j-i==1){res[i]=gcdz(v,t[i].b);return;}
    int m=(i+j)/2;
    split(2*k,i,m,v%z[2*k]);split(2*k+1,m,j,v%z[2*k+1]);
 }
};
int main(){
 int cases;cin>>cases;
 Z H;mpz_ui_pow_ui(H.get_mpz_t(),10,3301);
 while(cases--){
    int n,m;cin>>n>>m;
    map<int,Tab> t;
    for(int i=0;i<n;i++){
        int d,h,a,b,x,y;cin>>d>>h>>a>>b>>x>>y;
        t[d].gen(d,h,a,b,x,y,H);
    }
    map<int,vector<int>> r;
    int d=0;
    for(int i=0;i<m;i++){int b,c;cin>>d>>b>>c;r[b].push_back(c);}
    assert(cin);
    const auto& A=t.at(d).tab;
    Tree tree(A);
    Z p=1;
    for(const auto& it:t)if(it.first!=d){
        const auto& list=it.second.tab;
        p=p*prods(list,0,list.size())%tree.z[1];
    }
    tree.split(1,0,A.size(),p);
    int maxbits=0;
    for(auto&v:tree.res)maxbits=max(maxbits,bits(v));
    cout<<"first mode "<<d<<" "<<t[d].m<<" "<<A.size()<<" "<<maxbits<<endl;
    for(const auto& it:r)for(int c:it.second){
        int b=it.first;
        const auto& B=t.at(b).tab;
        const auto& C=t.at(c).tab;
        size_t i=0,j=0;
        // All pairs of the other two modes with comparable traces.
        Z high=1;
        long count=0;
        for(auto& x:B){
            while(i<C.size()&&x.a>1200*C[i].a)++i;
            while(j<C.size()&&C[j].a<=1200*x.a)++j;
            for(size_t u=i;u<j;u++){
                Z z=gcdz(x.b,C[u].b);
                if(z>high)high=z;
                ++count;
            }
        }
        int top=0;
        for(size_t k=0;k<A.size();k++){
            Z z=Z(2000)*d*b*c*high*high*tree.res[k];
            if(A[k].a<=z*z)top=bits(A[k].a);
        }
        cout<<d<<" "<<b<<" "<<c<<" "<<count<<" "<<high<<" "<<top<<endl;
    }
 }
}
