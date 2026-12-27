"""Two dimension spectra, compared before reconstruction of the fusion rules."""

from fractions import Fraction as Q
from itertools import combinations_with_replacement
from math import gcd
from typing import NamedTuple

from quartic_fields import (
    ONE,
    Field,
    divide,
    fields,
    minus,
    quadratic_rays,
    rays,
    scale,
    square_root,
)

HEIGHT = 10**41


class Pair(NamedTuple):
    """Complement is a quadratic field, with either rational or mixed codegree."""

    disc: int
    trace: int
    norm: int
    ratio_trace: int


def fourier_num(K, v):
    """Squares of the nonconstant Fourier coefficients of v, times 32."""
    _, b, x, y = v
    _, d, e, f = K.diagonal
    if K.cyclic:
        return 2 * d * b * b, e * (x * x + y * y), e * (x * x + y * y)
    return 2 * d * b * b, 2 * e * x * x, 2 * f * y * y


class Dimension:
    def __init__(self, K, w, n):
        self.K, self.w, self.n = K, w, n
        self.adj = K.adjugate(w)
        assert K.mul(self.adj, w) == scale(ONE, n)
        self.s = Q(self.adj[0], 4 * n)
        self.units = tuple(divide(K.mul(w, g), n) for g in K.orbit(self.adj))
        self.squares = tuple(Q(b, 32 * n * n) for b in fourier_num(K, self.adj))

    def trace(self, z):
        return Q(self.K.mul(z, self.adj)[0], 4 * self.n)

    def energy(self, pair):
        costs = list(self.squares)
        if isinstance(pair, Pair) and pair.ratio_trace != 2:
            d, L, M, x = pair
            costs[self.K.ds.index(d)] += 2 * Q(L, M) ** 2 * Q(x - 2, x + 2)
        return costs

    def moment(self, i, j, pair=None):
        ans = self.trace(self.K.mul(self.units[i], self.units[j])) + 1 - self.s
        if isinstance(pair, Pair) and pair.ratio_trace != 2:
            fixed = (0, 1 + self.K.ds.index(pair.disc))
            if i not in fixed and j not in fixed:
                ans += (pair.ratio_trace - 2) * (1 - self.s)
        return ans


def scale_gcd(K, adj, n, units, j):
    """A possible scale divides the return value. Zero rejects the ray."""
    a = K.orbit(adj)
    other = [k for k in (1, 2, 3) if k != j]
    mons = [minus(a[j], a[0]), minus(a[other[0]], a[other[1]])]
    g = 0
    for i in [j] + other:
        layer = list(mons)
        for _ in range(3):
            layer = [K.mul(z, units[i]) for z in layer]
            mons.extend(layer)
            for z in layer:
                g = gcd(g, z[0])
                if g and (g % (4 * n) or g <= adj[0]):
                    return 0
    assert g
    return g // (4 * n)


def ordinary_scales(K, w, n):
    if n > HEIGHT:
        return
    adj = K.adjugate(w)
    # Test the projection bound at the least mass, 1/2.
    b = fourier_num(K, adj)
    if adj[0] < 2 * n or any(
        d * v > 8 * gcd(d, 2) * adj[0] ** 2 for d, v in zip(K.ds, b)
    ):
        return
    if any(K.sign(minus(w, g)) <= 0 for g in K.orbit(w)[1:]):
        return
    units = tuple(divide(K.mul(w, g), n) for g in K.orbit(adj))
    admissible = {}
    for j in K.axes:
        c = scale_gcd(K, adj, n, units, j)
        lo, hi = adj[0] // (4 * n) + 1, adj[0] // (2 * n)
        if not c or hi < lo:
            continue
        # Enumerate either a possible scale or its complementary divisor.
        if hi <= c // lo:
            scales = (h for h in range(lo, hi + 1) if c % h == 0)
        else:
            scales = (
                c // k for k in range((c + hi - 1) // hi, c // lo + 1) if c % k == 0
            )
        for h in scales:
            m = n * h**4
            if not 3 * K.disc <= m <= HEIGHT or m % K.disc:
                continue
            if any(d * v > 32 * gcd(d, 2) * (n * h) ** 2 for d, v in zip(K.ds, b)):
                continue
            admissible.setdefault(h, []).append(j)
    for h, js in admissible.items():
        D = Dimension(K, scale(w, h), n * h**4)
        assert Q(1, 2) <= D.s < 1
        yield D, js


def complements(D, js):
    a, b = (1 - D.s).as_integer_ratio()
    if tuple(js) == D.K.axes:
        for f in range(4, 2 * b // a + 1):
            if f * a > b and (b * f) % (f * a - b) == 0:
                yield (f, b * f // (f * a - b))
    cap = D.w[0] // 4
    for j in js:
        d = D.K.ds[j - 1]
        for m, u, v, x in quadratic_rays(d, cap, 1):
            if v <= 0:
                continue
            k, rem = divmod(u * b, m * a)
            if rem or k < 1:
                continue
            L, M = k * u, k * k * m
            if L < 2 * d or L > 2 * cap or L % d:
                continue
            index2, rem = divmod(D.n * M, D.K.disc * d)
            if rem or square_root(index2) is None:
                continue
            pair = Pair(d, L, M, x)
            if d * D.energy(pair)[j - 1] <= gcd(d, 2):
                yield pair


def signed_dimensions(D):
    K = D.K
    cap = D.w[0] // 4
    for w, n in rays(K, cap, min(cap, 600)):
        if any(K.sign(minus(w, g)) < 0 for g in K.orbit(w)[1:]):
            continue
        adj = K.adjugate(w)
        least = adj[0] // (4 * n) + 1
        greatest = min(adj[0] // (2 * n), 16 * cap // w[0])
        for h in range(least, greatest + 1):
            if n * h**4 % D.n:
                continue
            e = scale(w, h)
            if K.sign(minus(D.w, e)) <= 0:
                continue
            num = K.mul(e, D.adj)
            if any(z % D.n for z in num):
                continue
            alpha = divide(num, D.n)
            if K.integral(alpha):
                copies = K.orbit(alpha)
                if all(K.sign(minus(g, alpha)) > 0 for g in copies[1:]):
                    yield Dimension(K, e, n * h**4), copies


def descent(D, pair, count, hits):
    K, costs = D.K, D.energy(pair)
    for E, _ in signed_dimensions(D):
        count["ratio"] += 1
        # u = c P_R and v = c |hat q|^2 in each nonconstant mode.
        modes = [(c * u, c * v) for c, u, v in zip(K.ds, costs, E.squares)]
        if any(v > gcd(c, 4) or 2 * u + v > 4 for c, (u, v) in zip(K.ds, modes)):
            continue
        count["projection"] += 1
        limit = scale(ONE, 600)
        if any(K.sign(minus(limit, w)) <= 0 for w in K.orbit(E.w)[1:]):
            continue
        count["other_embeddings"] += 1
        assert K.ds == (8, 12, 24)
        def reciprocal(V):
            # Coordinates of 480/V. The adjugate uses denominator 16.
            assert all(30 * r % V.n == 0 for r in V.adj)
            return tuple(30 * r // V.n for r in V.adj)

        hits.append((K.ds, pair, reciprocal(D), reciprocal(E), modes[2]))
        # Local integrality, Theorem 6.20, equation (6.21).
        if all(u <= 2 and v <= (2 - u) ** 2 for u, v in modes):
            count["joint"] += 1


def ordinary_spectra(counts):
    for ds in fields():
        K = Field(ds)
        c = counts[K.cyclic]
        c["fields"] += 1
        for w, n in rays(K, HEIGHT, 1000):
            c["rays"] += 1
            for D, js in ordinary_scales(K, w, n):
                c["dimensions"] += 1
                for pair in complements(D, js):
                    tests = (
                        D.moment(i, j, pair)
                        for i, j in combinations_with_replacement((1, 2, 3), 2)
                    )
                    if all(m.denominator == 1 and m >= 1 for m in tests):
                        c["mixed" if isinstance(pair, Pair) else "rational"] += 1
                        yield D, pair
