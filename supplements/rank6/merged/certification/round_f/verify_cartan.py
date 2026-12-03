"""Compare every Chapter 12 cubic trace with the Chapter 13 Izumi tensor.

Compute in the rational algebra with basis r^a s^b h^c i^d t^e x^f
(0/1 exponents), in the order printed in the manuscript. Sparse basis
coordinates have a common positive denominator. All equality checks
are rational. Directed intervals are used only to select the sign of a
real square root after its square has been checked exactly.
"""
import argparse
import json
from collections import defaultdict
from fractions import Fraction
from functools import cache
from itertools import permutations, product
from math import gcd, lcm
from pathlib import Path

import mpmath as mp
from sympy import Matrix


ZERO = ((), 1)
# Pairs give the coefficient and the basis index in each generator's square.
SQUARE_RELATIONS = (
    ((5, 0),),
    ((3, 0),),
    ((Fraction(-2, 15), 0), (Fraction(1, 15), 1)),
    ((-1, 0),),
    ((10, 0), (2, 1)),
    ((Fraction(-1, 4), 0), (Fraction(1, 8), 1),
     (Fraction(-1, 96), 18), (Fraction(1, 160), 19)),
)
STRUCTURE_DENOMINATOR = 7200


@cache
def reduce_monomial(exponents):
    repeated = next((j for j in reversed(range(6)) if exponents[j] > 1), None)
    if repeated is None:
        index = sum(value << j for j, value in enumerate(exponents))
        return {index: Fraction(1)}
    residual = list(exponents)
    residual[repeated] -= 2
    result = defaultdict(Fraction)
    for scalar, mask in SQUARE_RELATIONS[repeated]:
        powers = tuple(e + ((mask >> j) & 1) for j, e in enumerate(residual))
        for index, weight in reduce_monomial(powers).items():
            result[index] += scalar * weight
    return {index: value for index, value in result.items() if value}


@cache
def basis_product(left, right):
    powers = tuple(((left >> j) & 1) + ((right >> j) & 1) for j in range(6))
    reduced = reduce_monomial(powers)
    scaled = {index: value * STRUCTURE_DENOMINATOR for index, value in reduced.items()}
    assert all(value.denominator == 1 for value in scaled.values())
    return tuple((index, int(value)) for index, value in scaled.items())


def normalized(coefficients, denominator):
    terms = sorted((index, value) for index, value in coefficients.items() if value)
    if not terms:
        return ZERO
    common = gcd(denominator, *(abs(value) for _, value in terms))
    return tuple((index, value // common) for index, value in terms), denominator // common


def basis(index):
    return (((index, 1),), 1)


@cache
def mul(left, right):
    if not left[0] or not right[0]:
        return ZERO
    result = defaultdict(int)
    for i, a in left[0]:
        for j, b in right[0]:
            for k, weight in basis_product(i, j):
                result[k] += a * b * weight
    return normalized(result, STRUCTURE_DENOMINATOR * left[1] * right[1])


@cache
def factor(value, numerator, denominator=1):
    return normalized({k: numerator * v for k, v in value[0]}, value[1] * denominator)


@cache
def add(left, right):
    if left == ZERO:
        return right
    if right == ZERO:
        return left
    denominator = lcm(left[1], right[1])
    result = defaultdict(int)
    for terms, divisor in (left, right):
        for index, value in terms:
            result[index] += denominator // divisor * value
    return normalized(result, denominator)


def sm(*values):
    result = ZERO
    for value in values:
        result = add(result, value)
    return result


def conj(value):
    return tuple((k, -v if k & 8 else v) for k, v in value[0]), value[1]


def check(tensor_path):
    data = json.loads(tensor_path.read_bytes())
    values = []
    for row in data['values']:
        rational = list(map(Fraction, row))
        common = lcm(*(v.denominator for v in rational))
        values.append(normalized({j: int(common * v) for j, v in enumerate(rational) if v}, common))
    entry_indices = data['indices']

    def b(g, r, s, t, u):
        return values[entry_indices[g][r][s][t][u]]

    one, r, s, i, t = map(basis, [0, 1, 2, 8, 16])
    q = factor(sm(r, factor(one, -1), mul(i, t)), 1, 4)
    qs = [one]
    for _ in range(4):
        qs.append(mul(qs[-1], q))
    xi = factor(add(one, mul(i, s)), 1, 2)
    c = [xi] * 4 + [conj(xi)] * 4
    omega = [factor(mul(z, z), (-1)**j) for j, z in enumerate(c)]

    # Cap compressions and crossed traces at frequency zero.
    for j, k in product(range(4), repeat=2):
        val = factor(sm(*(b(0, v, w, v, w) for v in [2 * j, 2 * j + 1] for w in [2 * k, 2 * k + 1])), 1, 2)
        assert val == add(one, factor(r, -(2 + int(k == (j ^ 1))), 5))
    for j in range(4):
        total = sm(*(b(0, v, w, w, v) for v in [2 * j, 2 * j + 1] for w in [2 * j, 2 * j + 1]))
        target = sm(one, factor(r, -2, 5), factor(mul(mul(i, s), sm(r, factor(one, -2))), 1 if j < 2 else -1, 3))
        assert total == target

    def mixed(k, a, g, l, m):
        """Entry (l,m) in sqrt(2) times the matrix Y_a(g) for type k."""
        p = 2 * k
        ll = l ^ 1
        if a == 0:
            v = add(b(g, p, p, ll, m), b(g, p + 1, p + 1, ll, m))
        elif a == 1:
            v = mul(i, add(b(g, p + 1, p + 1, ll, m), factor(b(g, p, p, ll, m), -1)))
        else:
            v = factor(mul(i, add(b(g, p, p + 1, ll, m), b(g, p + 1, p, ll, m))), -1)
        return factor(mul(conj(c[l]), v), (-1) ** l)
    matrices = [[{} for g in range(5)] for a in range(3)]

    @cache
    def fourier_weight(g):
        return factor(mul(r, qs[4 * (g * g) % 5]), 1, 5)
    # The matrices here are sqrt(2) times Z. The trace prefactor becomes 1/(12i).
    results = []
    for k in range(4):
        for a, g in product(range(3), range(5)):
            d = {}
            for l, m in product(range(8), repeat=2):
                v = sm(*(mul(fourier_weight(g - dh), mixed(k, a, dh, l, m)) for dh in range(5)))
                if v != ZERO:
                    d[l, m] = v
            assert all(conj(v) == d[m, l] for (l, m), v in d.items())
            for l, m in product(range(8), repeat=2):
                left = mul(d.get((m ^ 1, l), ZERO), omega[m ^ 1])
                right = mul(omega[l], d.get((l ^ 1, m), ZERO))
                assert add(left, right) == ZERO  # Z^T Omega + Omega Z

            matrices[a][g] = d
        trace = {}
        for a, b0, c0 in permutations(range(3)):
            sign = (-1) ** (int(a > b0) + int(a > c0) + int(b0 > c0))
            for g, frequency_s, frequency_t in product(range(5), repeat=3):
                key = (frequency_s, frequency_t)
                vals = []
                first, second, third = (matrices[a][g], matrices[c0][(g + frequency_t) % 5], matrices[b0][(g + frequency_s) % 5])
                for (l, m), val in first.items():
                    for n in range(8):
                        v1 = second.get((m, n))
                        v2 = third.get((n, l))
                        if v1 and v2:
                            vals.append(mul(val, mul(v1, v2)))
                trace[key] = add(trace.get(key, ZERO), factor(sm(*vals), sign))
        results.append({key: factor(mul(i, v), -1, 12) for key, v in trace.items()})
        print('contracted all 25 cubic traces for type', k, flush=True)
    # Express sqrt(15-6r) in the original field.
    second_radical = factor(mul(s, mul(sm(factor(one, 3), factor(r, -1)), t)), 1, 4)
    assert mul(second_radical, second_radical) == sm(factor(one, 15), factor(r, -6))
    ell_zero = factor(mul(s, sm(factor(one, -33), factor(r, 14))), 1, 180)
    ell_offset = factor(mul(mul(s, second_radical), sm(factor(one, 4), r)), 1, 540)
    ell_plus = add(ell_zero, ell_offset)
    ell_minus = add(ell_zero, factor(ell_offset, -1))
    alpha = factor(sm(factor(one, 5), factor(r, -2), factor(second_radical, -1)), 1, 180)
    beta = factor(sm(factor(one, 5), factor(r, -1), mul(sm(r, factor(one, -1)), second_radical)), 1, 360)
    root_square = factor(sm(factor(r, 3), factor(second_radical, -1)), 1, 2)

    def coeff(v, k):
        return Fraction(dict(v[0]).get(k, 0), v[1])
    # Recover a from one trace by inversion in Q(r,s,t), then verify its square and all traces.
    subfield_basis = [0, 1, 2, 3, 16, 17, 18, 19]
    multiplication = Matrix([[coeff(mul(alpha, basis(j)), k) for j in subfield_basis] for k in subfield_basis])
    inverse_coordinates = multiplication.inv() * Matrix([1] + [0] * 7)
    alpha_inverse = sm(*(factor(basis(k), int(v.p), int(v.q)) for k, v in zip(subfield_basis, inverse_coordinates)))
    assert mul(alpha, alpha_inverse) == one
    a = mul(alpha_inverse, add(results[0][0, 1], factor(ell_minus, -1)))
    assert mul(a, a) == root_square
    # Directed real intervals select the positive root. All identities use rational coefficients.
    mp.iv.dps = 45
    rr = mp.iv.sqrt(5)
    ss = mp.iv.sqrt(3)
    tt = mp.iv.sqrt(10 + 2 * rr)
    embedding = (rr, ss, mp.iv.sqrt((rr - 2) / 15), 0, tt, mp.iv.sqrt((-120 + 60 * rr + ss * (3 * rr - 5) * tt) / 480))
    root_interval = mp.iv.mpf(0)
    for k, n in a[0]:
        assert k & 8 == 0
        w = mp.iv.mpf(n) / a[1]
        for z, u in enumerate(embedding):
            if k & (1 << z):
                w *= u
        root_interval += w
    assert root_interval > 0
    centre = factor(sm(factor(one, 2), factor(r, -1)), 1, 30)
    offset = factor(second_radical, 1, 270)
    targets = [
        factor(mul(s, sm(r, factor(one, -2))), 2, 15),
        add(ell_minus, mul(a, alpha)),
        add(ell_plus, mul(a, beta)),
        add(ell_plus, factor(mul(a, beta), -1)),
        add(ell_minus, factor(mul(a, alpha), -1)),
        mul(s, add(centre, factor(offset, -1))),
        mul(s, add(centre, offset)),
    ]
    patterns = [(0, 1, 2, 3, 4, 5, 6), (0, 4, 3, 2, 1, 5, 6), (0, 3, 1, 4, 2, 6, 5), (0, 2, 4, 1, 3, 6, 5)]
    for k, tab in enumerate(results):
        for (v, w), z in tab.items():
            assert z == tab[w, v] == tab[-v % 5, (w - v) % 5]
        for n, inds in enumerate([(0, 0), (0, 1), (0, 2), (0, 3), (0, 4), (1, 2), (1, 3)]):
            assert tab[inds] == factor(targets[patterns[k][n]], 1 if k < 2 else -1)
    print('All 16 zero-frequency cap entries, all four crossed traces, the 60 Hermitian matrices, and all 100 cubic traces match the printed identities in characteristic zero.')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    default = Path(__file__).resolve().parent.parent.parent / 'code/c5_40/exact_construction/exact_izumi_tensor.json'
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--tensor', type=Path, default=default)
    check(parser.parse_args().tensor)
