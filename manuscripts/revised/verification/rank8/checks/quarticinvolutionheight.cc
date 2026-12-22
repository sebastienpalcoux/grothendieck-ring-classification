// Product and remainder trees for the three biquadratic unit traces.
// Compile and run through quarticinvolutionheight.py.
#include "verification.hpp"
#include <algorithm>
#include <array>
#include <cassert>
#include <gmpxx.h>
#include <iostream>
#include <map>
#include <set>
#include <vector>

using namespace std;
using Z=mpz_class;

Z gcdz(const Z& a,const Z& b){
    Z c;
    mpz_gcd(c.get_mpz_t(),a.get_mpz_t(),b.get_mpz_t());
    return c;
}
Z power10(int n){
    Z a;
    mpz_ui_pow_ui(a.get_mpz_t(),10,n);
    return a;
}
int bits(const Z& n){return mpz_sizeinbase(n.get_mpz_t(),2);}

// a_i+b_i sqrt(d) is twice the i-th power of (x+y sqrt(d))/2.
struct Term{Z a,b;};
struct Axis{
    int d,x,y;
    int count(const Z& limit)const {
        Z a=x,b=2;
        int n=0;
        while(a<=limit){b=x*a-b;swap(a,b);++n;}
        return n;
    }
    Term term(int n)const{
        Z a=2,b=0;
        for(int i=30;i>=0;--i){
            b*=a;
            a=a*a-2;
            if((n>>i)&1){
                Z h=(x*a+d*y*b)/2;
                b=(y*a+x*b)/2;
                a=h;
            }
        }
        return {a,b};
    }
    vector<Term> terms(int n)const{
        vector<Term> v;
        Term a={2,0},b={x,y};
        for(int i=1;i<=n;++i){
            v.push_back(b);
            a={x*b.a-a.a,x*b.b-a.b};
            swap(a,b);
        }
        return v;
    }
    Z product(int first,int n)const{
        if(n<=8){
            auto [a,b]=term(first);
            Z c=(x*b+y*a)/2,z=1;
            for(int i=0;i<n;++i){z*=b;b=x*c-b;swap(b,c);}
            return z;
        }
        return product(first,n/2)*product(first+n/2,n-n/2);
    }
};

// A balanced tree on a short interval keeps the workspace bounded.
struct Tree{
    vector<Z> t;
    int n;
    Tree(const Axis& f,int first,int count):t(4*count),n(count){
        auto [a,b]=f.term(first);
        Z c=(f.x*b+f.y*a)/2;
        fill(1,n,f.x,b,c);
    }
    void fill(int k,int l,int x,Z& b,Z& c){
        if(l==1){
            t[k]=b;
            b=x*c-b;
            swap(b,c);
            return;
        }
        fill(2*k,l/2,x,b,c);
        fill(2*k+1,l-l/2,x,b,c);
        t[k]=t[2*k]*t[2*k+1];
    }
    void reduce(int k,int i,int l,const Z& z,vector<Z>& g)const{
        if(l==1){g[i]=gcdz(t[k],z);return;}
        reduce(2*k,i,l/2,z%t[2*k],g);
        reduce(2*k+1,i+l/2,l-l/2,z%t[2*k+1],g);
    }
};

vector<Z> factors(const Axis& f,int n,const Z& z){
    vector<Z> g(n+1);
    for(int i=n/2+1;i<=n;i+=1024){
        Tree u(f,i,min(n+1-i,1024));
        u.reduce(1,i,u.n,z%u.t[1],g);
    }
    // b_i divides b_(2i), so all smaller gcds follow by descent.
    for(int i=n/2;i>=1;--i)g[i]=gcdz(g[2*i],f.term(i).b);
    return g;
}

int main(){
    map<int,Axis> fields;
    map<int,Z> products;
    const Z smaller=power10(3040),larger=power10(9030);
    int n,m;
    cin>>n>>m;
    for(int j=0;j<n;++j){
        int d,x,y;
        cin>>d>>x>>y;
        assert(d>0&&d<=60&&x>2&&x<=38&&x*x-d*y*y==4);
        auto f=fields[d]=Axis{d,x,y};
        int l=f.count(smaller);
        products[d]=f.product(l/2+1,l-l/2);
    }
    map<int,vector<pair<int,int>>> cases;
    for(int j=0;j<m;++j){
        int d,b,c;
        cin>>d>>b>>c;
        cases[d].push_back({b,c});
    }
    assert(cin);
    for(const auto& [d,axes]:cases){
        const Axis& f=fields.at(d);
        set<int> others;
        for(auto [b,c]:axes){others.insert(b);others.insert(c);}
        Z product=1;
        for(int l:others)product*=products.at(l);
        int l=f.count(larger);
        auto z=factors(f,l,product);
        int high=1;
        for(const Z& a:z)high=max(high,bits(a));
        for(auto [b,c]:axes){
            auto B=fields.at(b).terms(fields.at(b).count(smaller));
            auto C=fields.at(c).terms(fields.at(c).count(smaller));
            size_t i=0,j=0;
            Z maximum=1;
            long count=0;
            for(const auto& p:B){
                while(i<C.size()&&p.a>1200*C[i].a)++i;
                while(j<C.size()&&C[j].a<=1200*p.a)++j;
                for(size_t k=i;k<j;++k){
                    ++count;
                    maximum=max(maximum,gcdz(p.b,C[k].b));
                }
            }
            int top=0;
            Z scale=Z(20000)*d*b*c*maximum*maximum;
            for(int k=1;k<=l;++k){
                Z w=scale*z[k],a=f.term(k).a;
                if(a<=w*w)top=bits(a);
            }
            cout<<d<<" "<<b<<" "<<c<<" "<<l<<" "<<high
                <<" "<<count<<" "<<maximum<<" "<<top<<endl;
        }
    }
}
