#include "verification.hpp"
// Generic modular evaluation of two triple products. Input from he40.py.
// Every scalar lies in [0,p), with p < 250,000,000. Thus even 140 products
// may be added in a uint64_t before reducing modulo p.
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>
using namespace std;
using u32 = uint32_t;
using u64 = uint64_t;
constexpr int NV = 733, NG = 53, ONE = 2*NV+NG, NMAX = 140;
using Mat = vector<u32>;
struct Term { int i, j, var, z, k; };
struct Test { int n; array<vector<Term>,6> words; };
void check(bool ok) { if (!ok) throw runtime_error("Invalid verification stream"); }

Mat multiply(const Mat& A, const Mat& B, int n, u32 p) {
    Mat C(n*n);
    for (int i=0; i<n; ++i) {
        u64 sum[NMAX] = {};
        for (int k=0; k<n; ++k) {
            u64 a = A[i*n+k];
            if (a) for (int j=0; j<n; ++j) sum[j] += a*B[k*n+j];
        }
        for (int j=0; j<n; ++j) C[i*n+j] = sum[j]%p;
    }
    return C;
}

int main() {
    ios::sync_with_stdio(false);
    cin.tie(nullptr);
    cin.exceptions(ios::badbit | ios::failbit);
    int nt; cin >> nt; check(nt==12);
    vector<Test> tests(nt);
    for (auto& t: tests) {
        cin >> t.n;
        check(t.n>0 && t.n<=NMAX);
        for (auto& w: t.words) {
            int count; cin >> count;
            check(count>0 && count<1000000);
            w.resize(count);
            for (auto& a: w) {
                cin >> a.i >> a.j >> a.var >> a.z >> a.k;
                check(0<=a.i && a.i<t.n && 0<=a.j && a.j<t.n);
                check(0<=a.var && a.var<=ONE && 0<=a.z && a.z<120 && 0<=a.k && a.k<=4);
            }
        }
    }
    int primes; cin >> primes; check(primes>0);
    for (int round=0; round<primes; ++round) {
        u32 p; cin >> p; check(p>120 && p<250000000);
        u32 coef[NV][64];
        for (auto& row: coef) for (auto& x: row) { cin >> x; check(x<p); }
        for (int embedding=0; embedding<64; ++embedding) {
            u32 root, h, value[ONE+1];
            cin >> root >> h; check(root<p && h<p);
            for (int i=2*NV; i<ONE; ++i) { cin >> value[i]; check(value[i]<p); }
            value[ONE] = 1;
            u32 z[121], hi[5];
            z[0]=1;
            for (int i=1; i<=120; ++i) z[i]=u64(z[i-1])*root%p;
            check(z[120]==1);
            u32 phi=(z[12]+z[108])%p;
            check(u64(h)*h%p==phi);
            hi[0]=1; hi[1]=u64(h)*(phi+p-1)%p;
            check(u64(hi[1])*h%p==1);
            for (int i=2; i<=4; ++i) hi[i]=u64(hi[i-1])*hi[1]%p;
            // Complex conjugation fixes h and sends z to z^{-1}.
            u32 basis[64], bar[64];
            for (int j=0; j<32; ++j) {
                basis[j]=z[j]; bar[j]=z[120-j];
                basis[32+j]=u64(h)*basis[j]%p;
                bar[32+j]=u64(h)*bar[j]%p;
            }
            for (int i=0; i<NV; ++i) {
                u64 s=0, t=0;
                for (int j=0; j<64; ++j) {
                    s+=u64(coef[i][j])*basis[j];
                    t+=u64(coef[i][j])*bar[j];
                }
                value[i]=s%p; value[NV+i]=t%p;
            }
            for (int k=0; k<nt; ++k) {
                const auto& t = tests[k];
                auto assemble = [&](int which) {
                    Mat A(t.n*t.n);
                    for (const auto& v: t.words[which]) {
                        u64 c = u64(value[v.var])*z[v.z]%p;
                        auto& q = A[v.i*t.n+v.j];
                        q = (q+c*hi[v.k])%p;
                    }
                    return A;
                };
                auto triple = [&](int first) {
                    Mat temp=multiply(assemble(first),assemble(first+1),t.n,p);
                    return multiply(temp,assemble(first+2),t.n,p);
                };
                auto l=triple(0), r=triple(3);
                if (l!=r) {
                    cerr << "Mismatch at p=" << p << ", embedding=" << embedding
                         << ", test=" << k << '\n';
                    for (int j=0; j<t.n*t.n; ++j) if (l[j]!=r[j]) {
                        cerr << "row=" << j/t.n << ", col=" << j%t.n
                             << ": " << l[j] << " != " << r[j] << '\n';
                        break;
                    }
                    return 1;
                }
            }
        }
        cout << "Prime " << p << ": 64 embeddings checked." << endl;
    }
}

