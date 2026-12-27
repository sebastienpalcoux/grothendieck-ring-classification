"""Sextic verification with integer and rational arithmetic only.

Run python3 -B -E -S checks/sextic.py rings.json at the top level.
Field elements are row vectors in the ordered integral bases in the paper.
The model file is used only to match the two quantum-group based rings.
"""

import json
import sys
from fractions import Fraction as F
from itertools import permutations, product
from math import gcd, isqrt, lcm

from quartic_lattice import hnf, reduce_basis
from sextic_bounds import indices


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def matvec(A, x):
    return tuple(dot(v, x) for v in A)


def transpose(A):
    return tuple(zip(*A))


def mulmat(A, B):
    return tuple(matvec(transpose(B), v) for v in A)


def invmat(A):
    n = len(A)
    rows = [[*map(F, v), *(F(i == j) for j in range(n))] for i, v in enumerate(A)]
    for i in range(n):
        j = next(j for j in range(i, n) if rows[j][i])
        rows[i], rows[j] = rows[j], rows[i]
        x = rows[i][i]
        rows[i] = [y / x for y in rows[i]]
        for j in range(n):
            if j != i and rows[j][i]:
                x = rows[j][i]
                rows[j] = [y - x * z for y, z in zip(rows[j], rows[i])]
    return tuple(tuple(row[n:]) for row in rows)


def determinant(A):
    rows = [list(v) for v in A]
    n = len(rows)
    old = sign = 1
    for i in range(n):
        if not rows[i][i]:
            j = next((j for j in range(i + 1, n) if rows[j][i]), None)
            if j == None:
                return 0
            rows[i], rows[j] = rows[j], rows[i]
            sign = -sign
        pivot = rows[i][i]
        for j in range(i + 1, n):
            x = rows[j][i]
            for k in range(i + 1, n):
                rows[j][k] = (pivot * rows[j][k] - x * rows[i][k]) // old
        old = pivot
    return old * sign


def plus(v, w):
    return tuple(a + b for a, b in zip(v, w))


def minus(v, w):
    return tuple(a - b for a, b in zip(v, w))


def scale(v, n):
    return tuple(a * n for a in v)


def flatten(n, v):
    u = scale(v, n)
    assert all(x.denominator == 1 for x in u)
    return tuple(int(x) for x in u)


B = tuple(tuple(int(i == j) for j in range(6)) for i in range(6))
O = B[0]
ZERO = (0,) * 6


def reduce_poly(t, coeffs):
    n = len(coeffs)
    v = [0] * n
    if t < n:
        v[t] = 1
        return v
    a = reduce_poly(t - 1, coeffs)
    return [x - coeffs[i] * a[-1] for i, x in enumerate([0, *a[:-1]])]


class Field:
    def __init__(self, a, b):
        self.a, self.b = a, b
        self.disc = a * b * b * lcm(a, b) ** 2
        if a == b:
            assert a == 13
            pol = (-1, 3, 6, -4, -5, 1)
            products = [
                [tuple(reduce_poly(i + j, pol)) for j in range(6)] for i in range(6)
            ]
            self.gamma = minus(scale(O, 2), B[1])
        else:
            assert gcd(a, b) == 1
            p = {7: (-1, -2, 1), 9: (1, -3, 0), 13: (1, -4, 1)}[b]
            q = {5: (-1, -1), 8: (-2, 0)}[a]

            def product_ij(i, j):
                v = reduce_poly(i % 3 + j % 3, p)
                w = reduce_poly(i // 3 + j // 3, q)
                return tuple(x * y for x in w for y in v)

            products = [[product_ij(i, j) for j in range(6)] for i in range(6)]
            self.gamma = minus(scale(O, 2 if b == 7 else -1), B[1]) if b != 13 else O
        self.cols = tuple(tuple(prod_ij) for prod_ij in products)
        self.trace = tuple(sum(prod_ij[j][j] for j in range(6)) for prod_ij in products)
        self.gram = tuple(tuple(dot(v, self.trace) for v in row) for row in products)
        assert determinant(self.gram) == self.disc
        if a == b:
            t = minus(B[2], scale(O, 2))
            images = [O]
            for j in range(5):
                images.append(self.mul(t, images[-1]))
        else:
            if b in (7, 9):
                t = minus(B[2], scale(O, 2))
            else:

                def cube(t):
                    return plus(
                        plus(O, self.mul(t, self.mul(t, t))),
                        minus(self.mul(t, t), scale(t, 4)),
                    )

                t = next(
                    v
                    for c in product(range(-3, 4), repeat=3)
                    if (v := (*c, 0, 0, 0)) != B[1] and cube(v) == ZERO
                )
            w = minus(scale(O, a % 2), B[3])
            seq = [O, t, self.mul(t, t)]
            images = seq + [self.mul(x, w) for x in seq]
        assert all(
            self.mul(images[i], images[j]) == matvec(transpose(images), self.cols[i][j])
            for i, j in product(range(6), repeat=2)
        )
        s = tuple(images)
        self.gals = [B]
        for i in range(6):
            self.gals.append(mulmat(self.gals[-1], s))
        assert self.gals.pop() == B and len(set(self.gals)) == 6
        self.quad = tuple(plus(x, y) for x, y in zip(B, self.gals[3]))

    def mult(self, x):
        return tuple(matvec(transpose(row), x) for row in self.cols)

    def mul(self, x, y):
        return matvec(transpose(self.mult(x)), y)

    def pow(self, x, n):
        if n == 0:
            return O
        return self.mul(self.pow(x, n - 1), x)

    def tr(self, x):
        return dot(self.trace, x)

    def norm(self, x):
        return determinant(self.mult(x))

    def form(self, x, y):
        return dot(matvec(self.gram, x), y)

    def acts(self, x):
        return [matvec(transpose(g), x) for g in self.gals]

    def costs(self, x):
        v = [self.form(x, y) for y in self.acts(x)]
        assert v[1] == v[5] and v[2] == v[4]
        a, b, c, d = v[:4]
        return a - 2 * b + 2 * c - d, a - b - c + d, a + b - c - d

    def period_lattice(self, h):
        """Intersect the trace dual of gamma O with trace 1 and the dyadic trace conditions."""
        a, b = self.a, self.b
        p = 3 if b == 9 else b
        j = 0
        while h % p == 0:
            h //= p
            j += 1
        if b == 13 and a != 13:
            assert j == 0
        k = next(i for i in range(1, 11) if i**3 == h)
        assert h == k**3
        gamma = scale(self.pow(self.gamma, j * (2 if a == b else 1)), k)
        assert abs(self.norm(gamma)) == h * h * p ** (2 * j)
        G = mulmat(self.mult(gamma), self.gram)
        M = invmat(G)
        n = lcm(*(x.denominator for row in M for x in row))
        vs = [flatten(n, v) for v in M]
        if a % 2:
            # Require trace to the cubic subfield integral at two.
            # sat conditions against the relative traces of each basis element
            d = n & -n
            for i in self.quad:
                lifted = [(self.form(i, v) % d, *v) for v in vs]
                H = hnf(lifted + [(d, *ZERO)])
                vs = [x[1:] for x in H[1:]]
                assert len(vs) == 6
        # affine trace-one slice
        rows = hnf([(self.tr(x), *x) for x in vs])
        if n % rows[0][0]:
            return
        u = scale(rows[0][1:], n // rows[0][0])
        V = [x[1:] for x in rows[1:]]
        assert len(V) == 5 and self.tr(u) == n and all(not self.tr(x) for x in V)
        return n, u, V


def ellipsoid(K, base, us, r):
    """List an affine lattice inside a trace ellipsoid by completing squares."""

    def form(x, y):
        return F(K.form(x, y))

    V = us[:]
    R = reduce_basis(V, form)
    n = len(V)
    A = [F(0)] * n
    for j in range(n):
        A[j] = (form(base, V[j]) - sum(A[i] * R[j][i] * R[i][i] for i in range(j))) / R[
            j
        ][j]
    radius = r - form(base, base) + sum(A[i] * A[i] * R[i][i] for i in range(n))
    x = [0] * n

    def rec(i, left):
        if i < 0:
            yield plus(base, matvec(transpose(V), x))
            return
        c = A[i] + sum(R[j][i] * x[j] for j in range(i + 1, n))
        lo = (-c) // 1
        span = isqrt(int(left / R[i][i])) + 1
        for z in range(lo - span, lo + span + 1):
            rem = left - (z + c) ** 2 * R[i][i]
            if rem >= 0:
                x[i] = z
                yield from rec(i - 1, rem)

    if radius >= 0:
        yield from rec(n - 1, radius)


def enum(a, b, H):
    K = Field(a, b)
    c = lcm(a, b)
    d = gcd(a, 2)
    V = F(1) + F(d, a) + F(2, b) + F(2 * d, c)
    visited = 0
    done = []
    for h in H:
        n, base, us = K.period_lattice(h)
        target, rem = divmod(n**6, K.disc * h * h)
        assert rem == 0
        count = norm = cost = 0
        found = []
        for x in ellipsoid(K, base, us, F(n * n, 6) * V):
            count += 1
            if K.norm(x) != target:
                continue
            norm += 1
            if any(t * r > n * n * gcd(t, 2) for t, r in zip((a, b, c), K.costs(x))):
                continue
            cost += 1
            if min(K.acts(x)) == x:
                found.append((n, x, K.costs(x)))
        visited += count
        assert norm == cost
        if found:
            assert h == 1 and norm == cost == 6 and len(found) == 1 and found[0][0] == n
            assert n == (13 if a == b else 35)
            done.append(found[0][1])
    print(
        "Field", a, b, "indices", H, "visited", visited, "numerators", done, flush=True
    )
    if (a, b) == (5, 7):
        z = K.mul(minus(scale(O, 3), B[3]), minus(scale(O, 2), B[1]))

        assert len(done) == 1 and done[0] in K.acts(z)
    elif (a, b) == (13, 13):
        assert len(done) == 1 and done[0] in K.acts(minus(scale(O, 2), B[1]))
    else:
        assert done == []
    return visited


def quantum(l, i, j):
    """Even SU(2)_l rules on the labels 0,2,...,l-1."""
    return range(abs(i - j), min(i + j, 2 * l - i - j) + 1, 2)


def compare(filename):
    def canon(t):
        return min(
            tuple(t[i][j][k] for i, j, k in product((0,) + p, repeat=3))
            for p in permutations(range(1, 6))
        )

    with open(filename, encoding="utf-8") as f:
        tables = {x["id"]: x["N"] for x in json.load(f)}
    for label, levels in (("1.34", (11,)), ("1.38", (3, 5))):
        basis = list(product(*(range(0, l, 2) for l in levels)))

        def coeff(x, y, z, levels=levels):
            return int(
                all(k in quantum(l, i, j) for l, i, j, k in zip(levels, x, y, z))
            )

        t = [[[coeff(x, y, z) for z in basis] for y in basis] for x in basis]
        assert canon(t) == canon(tables[label])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run Python with assertions enabled.")
    print("Trace vectors visited", sum(enum(a, b, H) for a, b, H in indices()))
    compare(sys.argv[1])
