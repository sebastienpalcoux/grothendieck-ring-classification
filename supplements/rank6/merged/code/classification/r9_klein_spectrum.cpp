// Exact zero-spectrum and one-spectrum tests of Liu--Palcoux--Ren--Vercleyen,
// Theorems 6.8 and 6.9. The rank-56 input has two composable corners.
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <vector>

using Mask = std::uint64_t;
using Triple = std::array<int, 3>;
struct Range { int first, past; };
constexpr int limit = 56;
int fusion[limit][limit][limit], dual[limit];
Mask support[limit][limit], multiplicity_one[limit][limit];

bool single(Mask z) { return z && !(z & (z - 1)); }

// The dot product of the corresponding nonnegative rows is exactly one.
bool dot_one(int a, int b, int c, int d) {
    const Mask common = support[a][b] & support[c][d];
    return single(common) && (common & multiplicity_one[a][b] & multiplicity_one[c][d]);
}

std::uint64_t check(const Range corners[2][2], int path, bool one) {
    int x[5];
    for (int i=0; i<5; ++i) x[i] = (path >> i) & 1;
    auto segment = [&](int i, int j) { return corners[x[i]][x[j]]; };
    const Range P=segment(0,1), Q=segment(1,2), R=segment(2,3), T=segment(3,4);
    const Range A=segment(2,4), B=segment(0,2), C=segment(0,4);
    const Range S=segment(1,4), W=segment(0,3);
    std::uint64_t count = 0;
    // (a,b,c,q,p,s,r,w,t) = (i1,...,i9) in the published criteria.
    for (int a=A.first; a<A.past; ++a)
    for (int b=B.first; b<B.past; ++b)
    for (int c=C.first; c<C.past; ++c) {
        if (fusion[b][a][c] != (one ? 0 : 1)) continue;
        std::vector<Triple> left, right;
        for (int p=P.first; p<P.past; ++p)
        for (int q=Q.first; q<Q.past; ++q) {
            if (!fusion[p][q][b]) continue;
            for (int s=S.first; s<S.past; ++s) {
                if (!fusion[q][a][s] || !fusion[p][s][c]) continue;
                if (one || dot_one(p,s,b,a) || dot_one(p,q,c,dual[a]) ||
                    dot_one(b,dual[q],c,dual[s])) left.push_back({p,q,s});
            }
        }
        if (left.empty()) continue;
        for (int r=R.first; r<R.past; ++r)
        for (int t=T.first; t<T.past; ++t) {
            if (!fusion[r][t][a]) continue;
            for (int w=W.first; w<W.past; ++w) {
                if (!fusion[b][r][w] || !fusion[w][t][c]) continue;
                if (one || dot_one(b,a,w,t) || dot_one(b,r,c,dual[t]) ||
                    dot_one(w,dual[r],c,dual[a])) right.push_back({r,t,w});
            }
        }
        for (auto [p,q,s]: left) for (auto [r,t,w]: right) {
            ++count;
            const Mask common = support[q][r] & support[dual[p]][w] & support[s][dual[t]];
            if (!one) {
                if (common) continue;
            } else {
                if (!single(common) || !(common & multiplicity_one[q][r] &
                    multiplicity_one[dual[p]][w] & multiplicity_one[s][dual[t]])) continue;
                int h = 0;
                while (!(common & (Mask(1) << h))) ++h;
                if (!(dot_one(p,h,b,r) || dot_one(p,q,w,dual[r]) ||
                      dot_one(b,dual[q],w,dual[h]))) continue;
                if (!(dot_one(p,s,w,t) || dot_one(p,h,c,dual[t]) ||
                      dot_one(w,dual[h],c,dual[s]))) continue;
                if (!(dot_one(q,a,h,t) || dot_one(q,r,s,dual[t]) ||
                      dot_one(h,dual[r],s,dual[a]))) continue;
            }
            std::cerr << (one ? "One-spectrum" : "Zero-spectrum") << " obstruction:";
            for (int label: {a,b,c,q,p,s,r,w,t}) std::cerr << " " << label;
            std::cerr << "\n";
            std::exit(1);
        }
    }
    return count;
}

int main(int argc, char **argv) {
    if (argc != 4) return 2;
    const int n = std::atoi(argv[3]);
    if (!(n > 0 && n <= limit)) return 2;
    std::FILE *ft = std::fopen(argv[1], "rb"), *fd = std::fopen(argv[2], "rb");
    if (!ft || !fd) return 2;
    for (int i=0; i<n; ++i) for (int j=0; j<n; ++j) {
        if (std::fread(fusion[i][j], sizeof(std::int32_t), n, ft) != static_cast<unsigned>(n)) return 2;
        for (int k=0; k<n; ++k) {
            if (fusion[i][j][k]) support[i][j] |= Mask(1) << k;
            if (fusion[i][j][k] == 1) multiplicity_one[i][j] |= Mask(1) << k;
        }
    }
    if (std::fread(dual, sizeof(std::int32_t), n, fd) != static_cast<unsigned>(n)) return 2;
    std::fclose(ft);
    std::fclose(fd);
    Range corners[2][2] = {{{0,n}, {0,0}}, {{0,0}, {0,0}}};
    if (n == 56) {
        corners[0][0] = {0,26}; corners[0][1] = {26,32};
        corners[1][0] = {32,38}; corners[1][1] = {38,56};
    }
    for (bool one: {false, true}) {
        std::uint64_t total = 0;
        for (int path=0; path<(n == 56 ? 32 : 1); ++path) total += check(corners, path, one);
        std::cout << "rank " << n << ", " << (one ? "one" : "zero")
                  << "-spectrum: no obstruction (" << total << " viable pairs)\n";
    }
}
