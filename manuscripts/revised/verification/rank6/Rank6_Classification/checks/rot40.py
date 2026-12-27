"""Exact small-power checks of cyclic spectra for C5+40 and its modular factor.

Standard Python 3.10+ alongside near40.py. Compute the rational Galois
average by Ramanujan traces. A Parseval check recovers the full coefficients.
"""

from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import gcd

from near40 import EXP, I, K, N, S, check, mm, root
from near40 import sqrt5 as r

if not __debug__:
    raise RuntimeError("Run without -O. The checks use assertions.")


@lru_cache(None)
def average(order):
    # Normalized trace of a primitive root of the indicated order.
    n, u, v = order, 1, 1
    p = 2
    while n > 1:
        if n % p == 0:
            n //= p
            if n % p == 0:
                return Fraction()
            u = -u
            v *= p - 1
        p += 1
    return Fraction(u, v)


@lru_cache(None)
def trace(n, T, j):
    def part(x, k):
        return (
            sum(
                (
                    v * average(30 * n // gcd(30 * n, n * i + k))
                    for i, v in enumerate(x.v)
                    if v
                ),
                Fraction(),
            )
            / x.d
        )

    return sum(part(x, ell * j) for ell, x in enumerate(T)) / n


@lru_cache(None)
def multiplicities(exp, T):
    n = len(T)
    v = [trace(n, T, exp - 30 * j) for j in range(n)]
    check(all(y.denominator == 1 and y >= 0 for y in v), (exp, T, v))
    c = tuple(y.numerator for y in v)
    check(sum(c) == T[0])
    check(n * sum(y * y for y in c) == sum(t * t.gal(-1) for t in T))
    return c


@lru_cache(None)
def powers(i, h):
    if h == 1:
        return N[i]
    M = powers(i, h - 1)
    return [[sum(M[a][x] * N[i][x][b] for x in I) for b in I] for a in I]


@lru_cache(None)
def modind(i, m, h):
    A = powers(i, h)
    return mm(S, [[A[a][b] * root(m * (EXP[a] - EXP[b])) for b in I] for a in I], S)


@lru_cache(None)
def coeff(h):
    A, B = 0, 1
    for _ in range(h - 1):
        A, B = B, 5 * A + 40 * B
    return A, B


def sixdim(z, h):
    A, B = coeff(h)
    return [A, A + 8 * B, 2 * A + 8 * B, 2 * A + 8 * B, B, 9 * B, *[2 * B] * 12][z]


@lru_cache(None)
def sixind(m, h):
    values = [sixdim(z, h) * root(m * EXP[z]) for z in I]
    out = [sum(a * b for a, b in zip(row, values)) for row in S]
    return {
        t: [
            u * sum(root(6 * (m * k * k - 2 * t * k)) for k in range(5)) / r
            for u in out
        ]
        for t in range(5)
    }


@lru_cache(None)
def lift(n, ell):
    h = gcd(n, ell)
    m, s = n // h, ell // h
    k = next(k for k in range(30) if gcd(s + k * m, 30 * m) == 1)
    return h, m, k, s + k * m


@lru_cache(None)
def twisted(c, x, a):
    return root(c) * x.gal(a)


def counts(n, i):
    labels = product(range(5), I) if not i else product(I, I)
    rows = []
    for a, b in labels:
        t = (6 * a * a + EXP[b] if not i else EXP[a] - EXP[b]) % 30
        T = [K(sixdim(b, n) if not i else powers(i, n)[a][b])]
        for ell in range(1, n):
            h, m, k, s = lift(n, ell)
            x = sixind(m, h)[a][b] if not i else modind(i, m, h)[a][b]
            T.append(twisted(t * k, x, s))
        rows += multiplicities(t, tuple(T))
    return min(rows), rows.count(0)


def main():
    for m in range(1, 31):
        u = (1 + 9 * (-1) ** m + 8 * int(m % 3 == 0)) // 2
        check(sixind(m, 1)[0][0] == [20 + r * u, 4 + u, 4 - u, 4 - u, 4 + u][m % 5])
    expected = {
        0: ((5, 5), 12),
        1: ((34, 3), 16),
        2: ((33, 3), 16),
        3: ((33, 3), 16),
        4: ((170, 41, 3, 2), 24),
        5: ((34, 3), 24),
        6: ((70, 25, 2), 22),
        12: ((70, 25, 2), 22),
    }
    for i, (missing, minimum) in expected.items():
        rows = [counts(n, i) for n in range(1, 10 if i else 6)]
        check([b for a, b in rows] == list(missing) + [0] * (len(rows) - len(missing)))
        check(min(a for a, b in rows[len(missing) :]) == minimum)
        print("Input", i, "missing counts", list(missing), "then minimum", minimum)
    print("All exact rotations meet the stated bounds and thresholds.")


if __name__ == "__main__":
    main()
