// All rank-four fusion rings with Frobenius-Perron dimension < 3600.
// g++ -std=c++17 -O2 census.cpp -o census && ./census
#include <algorithm>
#include <array>
#include <climits>
#include <iostream>
#include <set>

static_assert(INT_MAX>=2147483647);
using namespace std;
using Tensor = int[4][4][4];  // N[i][j][k] = [b_i b_j : b_k]
using Key = array<int,10>;

// Check associativity directly, then test 3600 I - sum N_i N_i^T > 0.
bool qualifies(const Tensor& N) {
    for (int i=1; i<=3; ++i) for (int j=1; j<i; ++j)
    for (int r=0; r<4; ++r) for (int s=0; s<4; ++s) {
        int z=0;
        for (int t=0; t<4; ++t)
            z += N[i][r][t]*N[j][t][s] - N[j][r][t]*N[i][t][s];
        if (z) return false;
    }
    int M[4][4];
    for (int r=0; r<4; ++r) for (int s=0; s<4; ++s) {
        M[r][s] = (r==s ? 3600 : 0);
        for (int i=0; i<4; ++i) for (int t=0; t<4; ++t)
            M[r][s] -= N[i][r][t]*N[i][s][t];
    }
    for (int n=1; n<=4; ++n) {
        int p[]={0,1,2,3};
        long long det=0;
        do {
            long long term=1;
            for (int i=0; i<n; ++i) {
                term *= M[i][p[i]];
                for (int j=0; j<i; ++j) if (p[j]>p[i]) term = -term;
            }
            det += term;
        } while (next_permutation(p,p+n));
        if (det<=0) return false;
    }
    return true;
}

set<Key> sd;
void record(int a,int b,int c,int d,int e,int f,int g,int h,int i,int j) {
    // Remaining two commutator equations, for early rejection.
    if (b*f-c*e+(d-f)*i+e*(j-h) || d*f-e*e+g*i-h*h+h*j-i*i+1) return;
    const Tensor N={
        {{1,0,0,0},{0,1,0,0},{0,0,1,0},{0,0,0,1}},
        {{0,1,0,0},{1,a,b,c},{0,b,d,e},{0,c,e,f}},
        {{0,0,1,0},{0,b,d,e},{1,d,g,h},{0,e,h,i}},
        {{0,0,0,1},{0,c,e,f},{0,e,h,i},{1,f,i,j}}
    };
    if (!qualifies(N)) return;
    Key best={a,b,c,d,e,f,g,h,i,j};
    int p[]={0,1,2,3};
    do {
        Key key{};
        int t=0;
        for (int u=1; u<=3; ++u) for (int v=u; v<=3; ++v)
        for (int w=v; w<=3; ++w) key[t++]=N[p[u]][p[v]][p[w]];
        best=min(best,key);
    } while (next_permutation(p+1,p+4));
    sd.insert(best);
}

// Exact division with quotient in the parameter range.
int div60(int p,int q) {
    if (p%q) return -1;
    int t=p/q;
    return (0<=t && t<60) ? t : -1;
}

void selfdual() {
    // b_1 of smallest nonunit dimension, b_2 and b_3 ordered so b<=c.
    for (int b=0; 2*b<=34; ++b) for (int c=b; b+c<=34; ++c)
    for (int d=0; d<=34; ++d) for (int f=0; f<=34; ++f)
    for (int e=0; e*e<(35-d)*(35-f); ++e)
    for (int a=0; a+b+c<=34; ++a) {
        const int U=b*b+d*d+e*e-1-a*d;
        const int V=b*c+e*(d+f-a);
        const int W=c*c+e*e+f*f-1-a*f;
        if (U<0 || V<0 || W<0) continue;
        if (!c) { // b=c=0
            if (U || V || W) continue;
            for (int g=0; g<60; ++g) for (int h=0; h<60; ++h)
            for (int i=0; i<60; ++i) if (e*(g-i)==(d-f)*h)
            for (int j=0; j<60; ++j) record(a,b,c,d,e,f,g,h,i,j);
            continue;
        }
        // Eliminating h,i,j leaves den*g=num. Keep the singular cases.
        const int den=e*(b*b-c*c)+(f-d)*b*c;
        const int num=(c*d-b*e)*c*c+(f-d)*c*U+e*(b*U-c*V);
        if (!den && num) continue;
        int lo=den ? div60(num,den) : 0;
        if (lo<0) continue;
        for (int g=lo; g<=(den ? lo : 59); ++g) {
            int h=div60(U-b*g,c);
            if (h<0) continue;
            int i=div60(V-b*h,c);
            if (i<0) continue;
            int j=div60(W-b*i,c);
            if (j>=0) record(a,b,c,d,e,f,g,h,i,j);
        }
    }
}

int nonselfdual() {
    // The only nontrivial relabelling, b_2 <-> b_3, preserves all six parameters.
    int count=0;
    for (int c=0; c<60; ++c) for (int d=0; d<60; ++d)
    for (int e=0; e<60; ++e) for (int f=0; f<60; ++f)
    if (f*f+d*d==1+c*c+e*e)
    for (int b=0; b<60; ++b) if (b*(c-d)==d*(f-e))
    for (int a=0; a<60; ++a) {
        const Tensor N={
            {{1,0,0,0},{0,1,0,0},{0,0,1,0},{0,0,0,1}},
            {{0,1,0,0},{1,a,b,b},{0,b,c,d},{0,b,d,c}},
            {{0,0,1,0},{0,b,c,d},{0,d,e,f},{1,c,e,e}},
            {{0,0,0,1},{0,b,d,c},{1,c,e,e},{0,d,f,e}}
        };
        if (qualifies(N)) ++count;
    }
    return count;
}

int main() {
    selfdual();
    int n=nonselfdual();
    cout << "self-dual " << sd.size() << "\nnon-self-dual " << n
         << "\ntotal " << sd.size()+n << '\n';
}
