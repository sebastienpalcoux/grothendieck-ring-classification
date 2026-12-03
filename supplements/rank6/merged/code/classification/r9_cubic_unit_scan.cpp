// Extended exact enumeration of the totally positive units in two cyclic cubic fields.
// Compile with c++ -O3 -std=c++17 r9_cubic_unit_scan.cpp -lgmpxx -lgmp.
#include <gmpxx.h>
#include <algorithm>
#include <array>
#include <cstdlib>
#include <iostream>
#include <vector>

using Z = mpz_class;
using E = std::array<Z,3>;
const E one = {1,0,0}, t_squared = {0,0,1};

struct Field {
    int conductor, n, m, ell;
    E sigma_t, sigma_t_squared;
    Field(int c, int a, int b, int d, E s):
        conductor(c),n(a),m(b),ell(d),sigma_t(s),sigma_t_squared(multiply(s,s)) {}
    E multiply(const E& x, const E& y) const {
        const Z z4=x[2]*y[2], z3=x[1]*y[2]+x[2]*y[1]-ell*z4;
        return {x[0]*y[0]-n*z3, x[0]*y[1]+x[1]*y[0]-n*z4-m*z3,
                x[0]*y[2]+x[1]*y[1]+x[2]*y[0]-m*z4-ell*z3};
    }
    E sigma(const E& x) const {
        return {x[0]+x[1]*sigma_t[0]+x[2]*sigma_t_squared[0],
                x[1]*sigma_t[1]+x[2]*sigma_t_squared[1],
                x[1]*sigma_t[2]+x[2]*sigma_t_squared[2]};
    }
    E adj(const E& x) const {
        E y=sigma(x);
        return multiply(y,sigma(y));
    }
    Z trace(const E& x) const {return 3*x[0]-ell*x[1]+(ell*ell-2*m)*x[2];}
};

std::vector<E> powers(const Field& k, const E& u, int bound) {
    const E inv=k.adj(u);
    std::vector<E> result(2*bound+1);
    result[bound]=one;
    for (int i=1; i<=bound; ++i) {
        result[bound+i]=k.multiply(result[bound+i-1],u);
        result[bound-i]=k.multiply(result[bound-i+1],inv);
    }
    return result;
}

void sieve(const Field& k, const Z& H, int bound) {
    const E w=k.sigma(t_squared), inverse_w=k.adj(w);
    const auto a=powers(k,t_squared,bound), b=powers(k,w,bound);
    const Z tr_limit=3*H;
    unsigned long tallied=0, screened=0;
    for (int i=-bound; i<=0; ++i) {
        // Lexicographically minimum of (i,j),(-j,i-j),(j-i,-i).
        const int first=std::max(-bound,2*i), last=std::min(bound,-i);
        E u=k.multiply(a[i+bound],b[first+bound]);
        E inverse=k.multiply(a[bound-i],b[bound-first]);
        for (int j=first; j<=last; ++j) {
            if (j > first) {u=k.multiply(u,w); inverse=k.multiply(inverse,inverse_w);}
            const std::array<int,2> ij={i,j}, other={-j,i-j}, third={j-i,-i};
            if (ij > other || ij > third || (!i && !j)) continue;
            if (k.trace(u)>tr_limit || k.trace(inverse)>tr_limit) continue;
            ++tallied;
            const E uv=k.sigma(k.sigma(inverse));
            E d={1+u[0]+uv[0],u[1]+uv[1],u[2]+uv[2]};
            Z content=gcd(gcd(d[0],d[1]),d[2]);
            for (auto& coefficient: d) coefficient/=content;
            const E q=k.adj(d);
            Z trq=k.trace(q);
            // Tr(1/d)=content, where d is now primitive.
            if (!mpz_divisible_p(trq.get_mpz_t(),content.get_mpz_t())) std::abort();
            const Z norm=trq/content;
            // A row of the trace pairing reduces each remaining trace to a dot product.
            const E r={k.trace(q), k.trace(k.multiply(q,{0,1,0})),
                        k.trace(k.multiply(q,t_squared))};
            Z g=0;
            auto consume=[&](const E& x) {
                Z t=(x[0]-1)*r[0]+x[1]*r[1]+x[2]*r[2];
                if (!mpz_divisible_p(t.get_mpz_t(),norm.get_mpz_t())) return false;
                g=gcd(g,t/norm);
                return g==0 || g>content;
            };
            if (!consume(inverse)) continue;
            const E v=k.sigma(u), z=k.sigma(v);
            if (!consume(v) || !consume(z) || !consume(k.sigma(inverse)) ||
                !consume(uv) || !consume(u)) continue;
            if (!consume(k.multiply(u,u)) || !consume(k.multiply(v,v)) ||
                !consume(k.multiply(z,z))) continue;
            if (g<=content) continue;
            ++screened;
            std::cout << "packet " << k.conductor << ' ' << i << ' ' << j << ' '
                      << content << ' ' << g << ' ' << d[0] << ' ' << d[1] << ' ' << d[2] << '\n';
        }
    }
    std::cout << "count " << k.conductor << ' ' << tallied << ' ' << screened << std::endl;
}

int main(int argc, char** argv) {
    if (argc!=3) return 2;
    const int exponent=std::atoi(argv[1]), c=std::atoi(argv[2]);
    if (exponent<=0 || (c!=7 && c!=9)) return 2;
    Z H;mpz_ui_pow_ui(H.get_mpz_t(),10,exponent);
    const Field k=c==7 ? Field(7,-1,-2,1,{-2,0,1}) : Field(9,1,-3,0,{-2,0,1});
    sieve(k,H,4*(exponent+1));
}
