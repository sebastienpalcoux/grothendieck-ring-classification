// Congruence check for quarticgeneratorunits.py. Elements are quadruples
// in the rational radical basis of quartic_field.py, reduced mod p.
#include "verification.hpp"
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <numeric>
#include <vector>
using namespace std;
using ll = long long;
using V = array<int,4>;
using Triple = array<int,3>;
using Row = array<int,6>;
const V zero{}, one{1,0,0,0};

int p,d,r,s,t,u,v,orientation;
V rot(V w) {
    if (orientation==1) return {w[0],(p-w[1])%p,(p-w[3])%p,w[2]};
    return {w[0],(p-w[1])%p,w[3],(p-w[2])%p};
}
V plusv(V a,V b) {
    for (int i=0;i<4;++i) a[i]=(a[i]+b[i])%p;
    return a;
}
V mul(V a,V b) {
    auto [A,B,X,Y]=a;
    auto [c,f,g,h]=b;
    ll j=ll(B)*g+ll(X)*f, k=ll(B)*h+ll(Y)*f;
    return {int((ll(A)*c+ll(d)*B*f+ll(r)*(ll(X)*g+ll(Y)*h))%p),
        int((ll(A)*f+ll(B)*c+ll(s)*(ll(X)*g-ll(Y)*h)
             +ll(t)*(ll(X)*h+ll(Y)*g)+16LL*p*p)%p),
        int((ll(A)*g+ll(X)*c+u*j+v*k)%p),
        int((ll(A)*h+ll(Y)*c+v*j-u*k+16LL*p*p)%p)};
}
ll trace_product(V a,V b) {
    return 4*(ll(a[0])*b[0]+ll(d)*a[1]*b[1]
        +ll(r)*(ll(a[2])*b[2]+ll(a[3])*b[3]));
}
int power(int x,int e) {
    int y=1;
    while (e) {
        if (e&1) y=y*x%p;
        x=x*x%p;
        e/=2;
    }
    return y;
}

// The entries are 1, A, A sigma(A), A sigma(A) kappa(A).
struct Unit {
    array<V,4> entry;
    V sum,inv{},product{};
    bool fixed;
    Unit(V x) {
        V z=mul(x,rot(x)), a=mul(z,rot(rot(x)));
        entry={one,x,z,a};
        sum=plusv(plusv(one,z),plusv(x,a));
        fixed=rot(rot(x))==x;
        if (sum!=zero) {
            V y=mul(rot(sum),rot(rot(sum)));
            y=mul(y,rot(rot(rot(sum))));
            V n=mul(y,sum);
            assert(n[0]>0 && n[1]==0 && n[2]==0 && n[3]==0);
            int i=power(n[0],p-2);
            for (int j=0;j<4;++j) inv[j]=y[j]*i%p;
            product=mul(inv,rot(rot(rot(inv))));
        }
    }
};

int S,T,G,H,M;
bool possible(const Unit& a,const Unit& b) {
    if ((! (M%p) || (a.sum==zero && T%p)) && !a.fixed) return false;
    if (b.sum==zero) {
        if (a.sum!=zero && S%p && M%p) return false;
        if (S%p) {
            V f=zero,x=a.entry[3];
            for (int i=0;i<4;++i) {
                f=plusv(f,mul(x,b.entry[i]));
                x=rot(x);
            }
            if (f!=zero) return false;
        }
        return true;
    }
    if ((trace_product(a.entry[3],b.inv)*S-G)%p) return false;
    return (trace_product(a.sum,b.product)*S*S-ll(T)*H)%p==0;
}

struct Prime {
    int ell,n,l;
    V g[3];
    vector<V> tab[3];
    void read() {
        cin>>ell>>n>>l;
        assert(ell>2 && ell<1000 && n>0 && n<2000 && l>0 && l<2000);
        for (int i=0;i<3;++i) {
            p=ell;
            V y=one;
            for (int &x:g[i]) cin>>x;
            for (int j=0;j<(i?l:n);++j) {
                tab[i].push_back(y);
                y=mul(y,g[i]);
            }
            assert(y==one);
        }
    }
    Unit pos(int a,int b,int c) const {
        return Unit(mul(mul(tab[0][a%n],tab[1][b%l]),tab[2][c%l]));
    }
};

int main() {
    ios::sync_with_stdio(false);
    cin.tie(nullptr);
    cin>>d;
    if (d==5) r=10,s=2,t=4,u=1,v=2;
    else {
        assert(d==8);
        r=8,s=2,t=2,u=2,v=2;
    }
    int np;
    cin>>np;
    vector<Prime> primes(np);
    for (auto &g:primes) g.read();
    int nc;
    cin>>nc;
    for (int i=0;i<nc;++i) {
        cin>>T>>S>>G>>H>>M;
        assert(0<T && 0<S && S<M && M<10000 && 0<G && 0<H);
        int nfix;
        cin>>nfix;
        vector<pair<int,int>> prog(nfix);
        for (auto &[a,b]:prog) cin>>a>>b;
        auto good=[&](int c,int m) {
            for (auto [a,b]:prog)
                if ((c-a)%gcd(b,m)==0) return true;
            return false;
        };
        for (int dir:{1,-1}) {
            orientation=dir;
            int n=1,l=1;
            vector<Row> work{{0,0,0,0,0,0}};
            for (const auto &g:primes) {
                if (work.empty()) break;
                p=g.ell;
                int N=lcm(n,g.n), L=lcm(l,g.l);
                assert(N<=10000 && L<=10000);
                vector<Row> left;
                for (auto [a,b,c,x,y,z]:work) {
                    vector<pair<Triple,Unit>> first,second;
                    for (int A=a;A<N;A+=n) if (good(A,N))
                      for (int B=b;B<L;B+=l) for (int C=c;C<L;C+=l)
                        first.push_back({{A,B,C},g.pos(A,B,C)});
                    if (first.empty()) continue;
                    for (int X=x;X<N;X+=n)
                      for (int Y=y;Y<L;Y+=l) for (int Z=z;Z<L;Z+=l)
                        second.push_back({{X,Y,Z},g.pos(X,Y,Z)});
                    for (const auto &[f,a1]:first)
                      for (const auto &[w,b1]:second)
                        if (possible(a1,b1))
                            left.push_back({f[0],f[1],f[2],w[0],w[1],w[2]});
                }
                n=N;
                l=L;
                work.swap(left);
            }
            cout<<i<<" "<<orientation<<" "<<n<<" "<<l<<" "<<work.size()<<"\n";
            for (auto &x:work) {
                for (auto k:x) cout<<k<<" ";
                cout<<"\n";
            }
        }
    }
    assert(cin);
}
