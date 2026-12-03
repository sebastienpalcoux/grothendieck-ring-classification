// Forward enumeration of the trace-one lattice ellipsoid. sextic_full_replay.py
// supplies exact rational Schur complements after clearing denominators.
#include <array>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>

using Integer = __int128_t;
using Coordinate = std::int64_t;
constexpr int dimension = 5;
constexpr int field_degree = 6;
constexpr int prime_count = 4;

struct Square {
    std::array<Integer, dimension> earlier{};
    Integer offset{}, denominator{}, weight{};
};

struct NormReduction {
    int prime{}, target{};
    std::array<std::array<int, dimension + 1>, field_degree> embeddings{};
};

Integer read_integer() {
    std::string token;
    if (!(std::cin >> token)) throw std::runtime_error("incomplete integer input");
    bool negative = token[0] == '-';
    Integer value = 0;
    for (size_t i = negative; i < token.size(); ++i) {
        if (token[i] < '0' || token[i] > '9') throw std::runtime_error("invalid integer");
        value = 10 * value + token[i] - '0';
    }
    return negative ? -value : value;
}

Integer floor_quotient(Integer x, Integer positive_denominator) {
    Integer y = x / positive_denominator;
    return y - (x < 0 && x % positive_denominator != 0);
}

Integer integer_sqrt(Integer n) {
    Integer r = static_cast<Integer>(std::sqrt(static_cast<long double>(n)));
    while ((r + 1) * (r + 1) <= n) ++r;
    while (r * r > n) --r;
    return r;
}

struct Enumeration {
    std::array<Square, dimension> squares{};
    std::array<NormReduction, prime_count> reductions{};
    std::array<Coordinate, dimension> x{};
    Coordinate count = 0;

    void visit(int index, Integer budget) {
        const Square& square = squares[index];
        Integer offset = square.offset;
        for (int j = 0; j < index; ++j) offset += square.earlier[j] * x[j];
        Integer radius = integer_sqrt(budget / square.weight);
        Integer lower = -floor_quotient(radius + offset, square.denominator);
        Integer upper = floor_quotient(radius - offset, square.denominator);
        if (upper < lower) return;
        if (lower < INT64_MIN || upper >= INT64_MAX) throw std::overflow_error("coordinate");
        Coordinate lo = static_cast<Coordinate>(lower), hi = static_cast<Coordinate>(upper);

        if (index + 1 < dimension) {
            for (Coordinate u = lo; u <= hi; ++u) {
                x[index] = u;
                Integer value = offset + square.denominator * u;
                visit(index + 1, budget - square.weight * value * value);
            }
            return;
        }

        count += hi - lo + 1;
        // Only the last coordinate varies along this interval. Evaluate the
        // constant part of each of the six residue embeddings once per interval.
        int constants[prime_count][field_degree]{};
        for (int h = 0; h < prime_count; ++h) {
            const auto& reduction = reductions[h];
            for (int j = 0; j < field_degree; ++j) {
                const auto& a = reduction.embeddings[j];
                Coordinate value = a[0];
                for (int k = 0; k < index; ++k) value += a[k + 1] * x[k];
                constants[h][j] = static_cast<int>(value % reduction.prime);
            }
        }

        for (Coordinate u = lo; u <= hi; ++u) {
            bool passes = true;
            for (int h = 0; h < prime_count; ++h) {
                const auto& reduction = reductions[h];
                Coordinate norm = 1;
                for (int j = 0; j < field_degree; ++j) {
                    Coordinate value = constants[h][j] + u * reduction.embeddings[j][dimension];
                    norm = norm * value % reduction.prime;
                }
                if ((norm + reduction.prime) % reduction.prime != reduction.target) {
                    passes = false;
                    break;
                }
            }
            if (passes) {
                x[index] = u;
                std::cout << "hit";
                for (Coordinate u_j : x) std::cout << ' ' << u_j;
                std::cout << '\n';
            }
        }
    }
};

int main() {
    try {
        Integer budget = read_integer();
        Enumeration enumeration;
        for (int i = 0; i < dimension; ++i) {
            auto& square = enumeration.squares[i];
            for (int j = 0; j < i; ++j) square.earlier[j] = read_integer();
            square.offset = read_integer();
            square.denominator = read_integer();
            square.weight = read_integer();
            if (square.denominator <= 0 || square.weight <= 0) throw std::runtime_error("invalid square");
        }
        for (auto& reduction : enumeration.reductions) {
            if (!(std::cin >> reduction.prime >> reduction.target) || reduction.prime < 2)
                throw std::runtime_error("invalid norm modulus");
            for (auto& embedding : reduction.embeddings) {
                for (int& a : embedding) {
                    if (!(std::cin >> a)) throw std::runtime_error("incomplete norm embedding");
                }
            }
        }
        if (budget >= 0) enumeration.visit(0, budget);
        std::cout << "count " << enumeration.count << '\n';
        return 0;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
