
// Direct comparison of both paths on every rank-twelve pentagon.
// klein.py checks the signed-integer bound and supplies the multiplication matrices.
// Compile and run through that script.
#ifdef NDEBUG
#error Assertions must be enabled
#endif

#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>

using Integer = std::int64_t;
using Vector = std::array<Integer, 8>;
using Residual = std::array<Vector, 4>;
using Matrix = std::array<Vector, 8>;
using Action = std::array<Matrix, 4>;

struct Scalar {
    int tag;
    Vector v;
};

// A fusion-tree path is a simple intermediate object and two channel numbers.
// Each nonzero transition to that path carries an index in the scalar table.
struct Transition {
    int object, first, second, scalar;
};

class Checker {
    static constexpr int rank = 12;
    static constexpr int paths = rank * 4 * 4;
    int D, mult[rank][rank][rank];
    std::vector<Scalar> values;
    std::vector<Action> multiply, conjugate;
    std::vector<std::vector<Transition>> changes;
    const Residual zero{};

    static int path(int x, int p, int q) {
        return x * 16 + p * 4 + q;
    }

    static int final_path(int z, int rho, int s, int delta, int kappa) {
        return (z * 4 + rho) * paths + path(s, delta, kappa);
    }

    // F^{abc}_t on one initial path.
    auto &column(int a, int b, int c, int t, int initial) {
        int sector = ((a * rank + b) * rank + c) * rank + t;
        return changes[sector * paths + initial];
    }

    static void add_product(Vector &y, const Vector &x, const Matrix &m) {
        for (int i = 0; i < 8; ++i)
            for (int j = 0; j < 8; ++j)
                y[j] += x[i] * m[i][j];
    }

    Scalar product(int a, int b) const {
        Scalar out{values[a].tag ^ values[b].tag, {}};
        add_product(out.v, values[a].v, multiply[b][values[a].tag]);
        return out;
    }

public:
    void read() {
        int nv, nf;
        std::cin >> nv >> nf >> D;
        assert(std::cin && nv == 3060 && nf == 144768 && D == 144);
        values.resize(nv);
        multiply.resize(nv);
        conjugate.resize(nv);
        changes.resize(rank * rank * rank * rank * paths);
        for (int i = 0; i < nv; ++i) {
            std::cin >> values[i].tag;
            assert(0 <= values[i].tag && values[i].tag < 4);
            for (auto &x : values[i].v) std::cin >> x;
            for (auto ptr : {&multiply[i], &conjugate[i]})
                for (auto &matrix : *ptr)
                    for (auto &col : matrix)
                        for (auto &x : col) std::cin >> x;
        }
        for (auto &u : mult) for (auto &v : u) for (auto &w : v) {
            std::cin >> w;
            assert(std::cin && 0 <= w && w <= 4);
        }
        for (int i = 0; i < nf; ++i) {
            int a, b, c, t, u, p, q, w, r, s, x;
            std::cin >> a >> b >> c >> t >> u >> p >> q >> w >> r >> s >> x;
            assert(std::cin);
            for (int j : {a, b, c, t, u, w}) assert(0 <= j && j < rank);
            assert(0 <= p && p < mult[a][b][u] && 0 <= q && q < mult[u][c][t]);
            assert(0 <= r && r < mult[b][c][w] && 0 <= s && s < mult[a][w][t]);
            assert(0 <= x && x < nv);
            column(a, b, c, t, path(u, p, q)).push_back({w, r, s, x});
        }
    }

    void unitarity() {
        int cols = 0, sectors = 0, count = 0;
        std::vector<Residual> gram(paths, zero);
        for (int a = 0; a < rank; ++a)
        for (int b = 0; b < rank; ++b)
        for (int c = 0; c < rank; ++c)
        for (int t = 0; t < rank; ++t) {
            int n1 = 0, n2 = 0;
            std::vector<Transition> transpose[paths];
            std::vector<int> domain;
            for (int u = 0; u < rank; ++u) {
                n1 += mult[a][b][u] * mult[u][c][t];
                n2 += mult[b][c][u] * mult[a][u][t];
                for (int p = 0; p < mult[a][b][u]; ++p)
                for (int q = 0; q < mult[u][c][t]; ++q) {
                    int id = path(u, p, q);
                    domain.push_back(id);
                    for (auto [w, r, s, x] : column(a, b, c, t, id))
                        transpose[path(w, r, s)].push_back({u, p, q, x});
                }
            }
            assert(n1 == n2 && n1 <= 34);
            if (n1) ++sectors;
            for (int id : domain) {
                ++cols;
                for (auto [w, r, s, x] : column(a, b, c, t, id)) {
                    for (auto [v, h, m, y] : transpose[path(w, r, s)]) {
                        int tag = values[x].tag;
                        auto &sum = gram[path(v, h, m)][tag ^ values[y].tag];
                        add_product(sum, values[x].v, conjugate[y][tag]);
                    }
                }
                gram[id][0][0] -= D * D;
                for (int other : domain) {
                    ++count;
                    assert(gram[other] == zero);
                }
            }
        }
        assert(sectors == 5064 && cols == 17024 && count == 157952);
        std::cout << "All " << sectors << " associators are unitary. "
                  << cols << " columns and " << count << " matrix entries." << std::endl;
    }

    void pentagons() {
        Integer count = 0, cols = 0, sectors = 0, terms = 0, short_terms = 0;
        std::vector<Residual> out(paths * 4 * rank, zero);
        for (int a = 0; a < rank; ++a)
        for (int b = 0; b < rank; ++b)
        for (int c = 0; c < rank; ++c)
        for (int d = 0; d < rank; ++d)
        for (int t = 0; t < rank; ++t) {
            std::vector<int> final;
            for (int z = 0; z < rank; ++z)
            for (int rho = 0; rho < mult[c][d][z]; ++rho)
            for (int s = 0; s < rank; ++s)
            for (int delta = 0; delta < mult[b][z][s]; ++delta)
            for (int kappa = 0; kappa < mult[a][s][t]; ++kappa)
                final.push_back(final_path(z, rho, s, delta, kappa));
            if (!final.empty()) ++sectors;
            int n = 0;
            for (int u = 0; u < rank; ++u)
            for (int mu = 0; mu < mult[a][b][u]; ++mu)
            for (int v = 0; v < rank; ++v)
            for (int nu = 0; nu < mult[u][c][v]; ++nu)
            for (int omega = 0; omega < mult[v][d][t]; ++omega) {
                ++cols;
                ++n;
                // (((ab)c)d) -> ((a(bc))d) -> (a((bc)d)) -> (a(b(cd)))
                const auto &first = column(a, b, c, v, path(u, mu, nu));
                for (auto [w, lambda, delta1, A] : first) {
                    const auto &second = column(a, w, d, t, path(v, delta1, omega));
                    for (auto [s, eta, kappa, B] : second) {
                        Scalar ab = product(A, B);
                        const auto &third = column(b, c, d, s, path(w, lambda, eta));
                        for (auto [z, rho, delta, C] : third) {
                            int l = final_path(z, rho, s, delta, kappa);
                            auto &sum = out[l][ab.tag ^ values[C].tag];
                            add_product(sum, ab.v, multiply[C][ab.tag]);
                            ++terms;
                        }
                    }
                }
                // (((ab)c)d) -> ((ab)(cd)) -> (a(b(cd))).
                // Multiply by the extra D since the long path uses three F entries.
                const auto &fourth = column(u, c, d, t, path(v, nu, omega));
                for (auto [z, rho, tau, A] : fourth) {
                    const auto &fifth = column(a, b, z, t, path(u, mu, tau));
                    for (auto [s, delta, kappa, B] : fifth) {
                        Scalar ab = product(A, B);
                        int l = final_path(z, rho, s, delta, kappa);
                        for (int h = 0; h < 8; ++h)
                            out[l][ab.tag][h] -= D * ab.v[h];
                        ++short_terms;
                    }
                }
                // Check all right paths, including zero entries. Reuse only
                // after each of the 32 coordinates has returned to zero.
                for (int id : final) {
                    ++count;
                    assert(out[id] == zero);
                }
            }
            assert(n == static_cast<int>(final.size()));
        }
        assert(sectors == 80768 && cols == 788480 && count == 43812864);
        assert(terms == 1519170560 && short_terms == 91363072);
        std::cout << "Pentagon verified on 12^4 quadruples. " << sectors << " sectors, "
                  << cols << " columns, " << count << " entries, " << terms
                  << " long and " << short_terms << " short terms.\n";
    }
};

int main() {
    Checker checker;
    checker.read();
    checker.unitarity();
    checker.pentagons();
}
