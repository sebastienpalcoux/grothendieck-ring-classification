
// Contract Izumi (8.24) over 64-component integer vectors.
// c5.py checks the signed-integer bound and supplies multiplication matrices.
// Compile and run through that script.
#ifdef NDEBUG
#error Assertions must be enabled
#endif

#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <utility>
#include <vector>

using Integer = std::int64_t;
using Value = std::array<Integer, 64>;
using Column = std::vector<std::pair<int, Integer>>;
using Matrix = std::array<Column, 64>;
using Tensor = int[5][8][8][8][8];

struct Entry {
    int first, second, value;
};

int sign(int i, int j) {
    return 1 - 2 * ((i + j) % 2);
}

int main() {
    int size;
    std::cin >> size;
    assert(std::cin && size > 0 && size < 50000);
    const Value zero{};
    std::vector<Value> numbers(size);
    std::vector<Matrix> matrices(size);
    for (int i = 0; i < size; ++i) {
        for (auto &c : numbers[i]) std::cin >> c;
        assert((i == 0) == (numbers[i] == zero));
        for (auto &column : matrices[i]) {
            int length;
            std::cin >> length;
            assert(std::cin && 0 <= length && length <= 64);
            for (int j = 0; j < length; ++j) {
                int index;
                Integer c;
                std::cin >> index >> c;
                assert(std::cin && 0 <= index && index < 64);
                column.emplace_back(index, c);
            }
        }
    }

    Tensor B, adjoint, weighted;
    int phase[5][5];
    Value offset[8];
    auto read_index = [&](int &i) {
        std::cin >> i;
        assert(std::cin && 0 <= i && i < size);
    };
    auto read_tensor = [&](Tensor &t) {
        for (auto &g : t) for (auto &r : g) for (auto &s : r)
            for (auto &row : s) for (auto &i : row) read_index(i);
    };
    read_tensor(B);
    read_tensor(adjoint);
    read_tensor(weighted);
    for (auto &row : phase) for (auto &i : row) read_index(i);
    for (auto &v : offset) for (auto &x : v) std::cin >> x;
    assert(std::cin);

    auto accumulate = [&](Value &out, const Value &in, int multiplier, int sg = 1) {
        const auto &m = matrices[multiplier];
        for (int i = 0; i < 64; ++i) {
            Integer t = in[i] * sg;
            if (t) for (auto [j, c] : m[i]) out[j] += t * c;
        }
    };

    // Arrange the last and middle factors by their two contraction indices.
    // A zero dictionary index is exactly the zero polynomial.
    std::vector<Entry> last[5][8][8], middle[5][8][8];
    for (int g = 0; g < 5; ++g)
    for (int j = 0; j < 8; ++j)
    for (int t = 0; t < 8; ++t)
    for (int p = 0; p < 8; ++p)
    for (int z = 0; z < 8; ++z) {
        if (int a = B[g][p][z][j][t])
            last[g][j][t].push_back({p, z, a});
        if (int a = weighted[g][p][z][j][t])
            middle[g][j][t].push_back({p, z, a});
    }

    // Work with one (k,v,w) at a time. Check every residual before reuse.
    std::vector<Value> block(5 * 8 * 8 * 8 * 8, zero);
    auto residual = [&](int h, int r, int u, int p, int z) -> Value& {
        return block[(((h * 8 + r) * 8 + u) * 8 + p) * 8 + z];
    };
    Integer count = 0, left = 0, right = 0, constants = 0;
    for (int k = 0; k < 5; ++k)
    for (int v = 0; v < 8; ++v)
    for (int w = 0; w < 8; ++w) {
        // Multiply first and third, then contract the middle term at g+h.
        for (int g = 0; g < 5; ++g)
        for (int j = 0; j < 8; ++j)
        for (int s = 0; s < 8; ++s) {
            int a = adjoint[g][v][w][j][s];
            if (!a) continue;
            for (int t = 0; t < 8; ++t)
            for (auto [p, z, c] : last[(g + k) % 5][j][t]) {
                Value ac{};
                accumulate(ac, numbers[a], c);
                for (int h = 0; h < 5; ++h)
                for (auto [r, u, b] : middle[(g + h) % 5][t][s]) {
                    accumulate(residual(h, r, u, p, z), ac, b);
                    ++left;
                }
            }
        }

        for (int h = 0; h < 5; ++h)
        for (int r = 0; r < 8; ++r)
        for (int u = 0; u < 8; ++u)
        for (int p = 0; p < 8; ++p)
        for (int z = 0; z < 8; ++z) {
            auto &res = residual(h, r, u, p, z);
            for (int l = 0; l < 8; ++l) {
                int a = B[k][p][l][v][r];
                int b = B[h][z][w ^ 1][l][u ^ 1];
                if (a && b) {
                    Value tmp{};
                    accumulate(tmp, numbers[a], b);
                    accumulate(res, tmp, phase[h][k], -sign(u, w));
                    ++right;
                }
            }
            // The negative constant on the right is added to the residual.
            if (r == u && w == (v ^ 1) && z == (p ^ 1)) {
                for (int i = 0; i < 64; ++i)
                    res[i] += sign(p ^ 1, v) * offset[u][i];
                ++constants;
            }
            assert(res == zero);
            ++count;
        }
    }
    assert(count == 6553600 && left == 21256352 && right == 613832 && constants == 12800);
    std::cout << "Verified " << count << " cubic identities. Products on the left "
              << left << ", on the right " << right << ", constants " << constants << ".\n";
}
