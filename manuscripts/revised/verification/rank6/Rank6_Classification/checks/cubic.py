"""Cubic proof in rank six. Run python3 -B -E -S checks/cubic.py rings.json.

Recompute the spectra from the trace bounds and recover all multiplication
tables directly. The model file is opened only for the final comparison.
Coordinates are on (1,r,r**2) with r the positive root.
Field arithmetic and trace routines adapt the rank-seven cubic certificate.
"""

import json
import sys
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, permutations, product
from math import gcd, isqrt

ONE, R = (1, 0, 0), (0, 1, 0)


def add(x, y):
    return tuple(a + b for a, b in zip(x, y))


def sub(x, y):
    return tuple(a - b for a, b in zip(x, y))


def scale(x, a):
    return tuple(a * i for i in x)


@lru_cache(None)
def factors(n):
    assert n > 0
    out = {}
    p = 2
    while p * p <= n:
        while n % p == 0:
            out[p] = out.get(p, 0) + 1
            n //= p
        p += 1
    if n > 1:
        out[n] = 1
    return out


def divisors(n):
    ds = [1]
    for p, e in factors(n).items():
        ds = [m * p**i for m in ds for i in range(e + 1)]
    return ds


class Field:
    """Integral coordinates on 1, r, r^2 in a simplest cubic field."""

    def __init__(self, c):
        self.c = c
        self.p = c if c != 9 else 3
        self.m = m = {7: -1, 9: 0, 13: 1, 19: 2}[c]
        self.S = (m + 2, m, -1)  # sigma r = -(r+1)/r
        self.U = (0, 0, 1)
        self.V = self.mul(self.S, self.S)
        self.tr2 = m * m + 2 * m + 6
        assert self.norm(R) == self.norm(self.S) == 1
        self.bases()
        self.logarithms()

    def mul(self, x, y):
        a, b, d = x
        e, f, g = y
        m = self.m
        h = d * g
        k = b * g + d * f + m * h
        return (
            a * e + k,
            a * f + b * e + h + (m + 3) * k,
            a * g + b * f + d * e + (m + 3) * h + m * k,
        )

    def power(self, x, r, n=None):
        if r < 0:
            assert self.norm(x) == 1
            return self.power(self.adj(x), -r, n)

        def mul(x, y):
            z = self.mul(x, y)
            return z if n is None else tuple(t % n for t in z)

        out = ONE
        while r:
            if r % 2:
                out = mul(x, out)
            x = mul(x, x)
            r //= 2
        return out

    def sig(self, x):
        a, b, d = x
        s, t, u = self.S
        v, w, z = self.V
        return a + b * s + d * v, b * t + d * w, b * u + d * z

    def adj(self, x):
        y = self.sig(x)
        return self.mul(y, self.sig(y))

    def norm(self, x):
        t = self.mul(x, self.adj(x))
        assert t[1:] == (0, 0)
        return t[0]

    def tr(self, x):
        a, b, d = x
        return 3 * a + self.m * b + self.tr2 * d

    def variance(self, x):
        return (3 * self.tr(self.mul(x, x)) - self.tr(x) ** 2) // 2

    def bases(self):
        units = {
            scale(self.mul(self.power(R, i), self.power(self.S, j)), sign)
            for i, j, sign in product(range(-6, 7), range(-6, 7), (-1, 1))
        }
        for i, j, k in product(range(-5, 6), range(-2, 3), range(-2, 3)):
            z = add((i, j, 0), scale(self.S, k))
            if abs(self.norm(z)) == 1 and self.tr(self.mul(z, z)) <= 31:
                assert z in units
        if self.c == 9:
            pi = (2, 1, 0)
            pi2 = self.mul(self.mul(pi, pi), self.adj(self.V))
            pairs = [(0, 0), (1, 2), (2, 1)]
        else:
            pi = (1, 1, 1)
            pi2 = self.mul(self.mul(pi, pi), self.adj(self.U))
            pairs = [(0, 0), (2, 1), (1, 2)]
        self.rays = []
        for j, ((x, y), z) in enumerate(zip(pairs, (ONE, pi, pi2))):
            C = self.p**j
            assert self.norm(z) == C
            unit = self.mul(self.power(self.U, x), self.power(self.V, y))
            assert self.power(z, 3) == scale(unit, C)
            self.rays.append((z, x, y, C, self.p if j else 1))

    def logarithms(self):
        for p in {7: (61,), 9: (7,), 13: (), 19: (67,)}[self.c]:
            x = self.power(self.U, p**3 - 1, p**3)
            assert x[0] % p == 1 and x[1] % p == x[2] % p == 0
            z = tuple((a - b) // p for a, b in zip(x, ONE))
            t = sub(z, scale(self.mul(z, z), p * pow(2, -1, p**2)))
            u = self.sig(t)
            minors = [t[i] * u[j] - t[j] * u[i] for i, j in ((0, 1), (0, 2), (1, 2))]
            assert gcd(p * p, *minors) == p


def shapes(f, bits, max_scale):
    """Return Z, A, B, C, delta and the three trace numerators."""
    b, u, v = {7: (124, 2, 6), 9: (187, 7, 4), 13: (265, 11, 3), 19: (350, 14, 2)}[f.c]

    def polynomial(x):
        return x**3 - 100 * f.m * x * x - 10000 * (f.m + 3) * x - 10**6

    assert polynomial(b) < 0 < polynomial(b + 1)
    assert b**8 > 2**u * 100**8 and (b + 101) ** 8 > 2**v * (b + 1) ** 8
    x = ONE
    for i in range(4 * bits // u + 1):
        y = x
        for k in range((4 * bits - 1 - u * i) // v + 1):
            for pi, a, _, C, d in f.rays:
                if i == a == 0:
                    continue
                z = f.mul(y, pi)
                A = f.tr(z)
                if A >= 2**bits:
                    continue
                t = f.sig(z)
                w = f.mul(t, f.sig(t))
                B = f.tr(w)
                G = (
                    B * B - 3 * A * C,
                    A * A * B - 9 * A * C,
                    f.tr(f.mul(w, f.mul(t, t))) - A * C,
                )
                assert all(h % C == 0 for h in G)
                if max_scale is None or gcd(*G) * max_scale > A * C:
                    yield z, A, B, C, d, tuple(h // C for h in G)
            y = f.mul(y, f.V)
        x = f.mul(x, f.U)


def partitions(n, m, count=3):
    """Return nondecreasing f_i >= 4 with sum(n/f_i)=m and f_i dividing n."""
    ds = sorted(d for d in divisors(n) if 4 * d <= n)

    def gen(j, u, r, seq):
        if r == 1:
            if ds[0] <= u <= ds[j] and n % u == 0:
                yield seq + (n // u,)
            return
        for k in range(j, -1, -1):
            d = ds[k]
            if r * d < u:
                break
            if d + (r - 1) * ds[0] <= u:
                yield from gen(k, u - d, r - 1, seq + (n // d,))

    if ds:
        yield from gen(len(ds) - 1, m, count, ())


def gap():
    out = []
    for A in range(4, 10):
        for C in range(1, (A**3 + 26) // 27):
            if A * A % C or C % 8 == 0:
                continue
            for B in range(C, (A * A + 2) // 3, C):
                if 0 < A * (4 * B - A * A) <= 9 * C:
                    out.append((A, B, C))
    assert out == [(7, 14, 7), (9, 21, 3)]


def ratios(f, cap):
    for z, A, B, C, d, G in shapes(f, cap.bit_length(), None):
        n = A * A * B * B - 4 * (B**3 + A**3 * C) - 27 * C * C + 18 * A * B * C
        r = isqrt(n)
        assert r > 0 and r * r == n
        for k in range(1, cap // A + 1):
            yield scale(z, k), k**3 * r


def signed():
    """Exhaust signed pairs using the local discriminant inequalities."""
    F = Field(7)
    rows = list(ratios(F, 16))
    rmax = max(r for a, r in rows)
    bits = (rmax * rmax * (1 + rmax * rmax)).bit_length()
    Zs = list(shapes(F, bits, None))
    exc = [v for v in Zs if 4 * v[2] > v[1] ** 2]
    reg = [v for v in Zs if 3 * (v[1] ** 2 - 3 * v[2]) <= v[1] ** 2]
    assert (len(rows), rmax, bits, len(Zs)) == (12, 203, 31, 924)
    bs = {b for a, r in rows for b in divisors(r)}
    out = []
    for Z, A, B, C, d, G in Zs:
        Ws = Zs if 4 * B > A * A else reg if 3 * (A * A - 3 * B) <= A * A else exc
        for b in bs:
            if gcd(*G) % b:
                continue
            for W, R0, S, T, e, J in Ws:
                L = A + b * R0
                if L >= 2**bits or L % b or L % d:
                    continue
                M = L // b
                if M % e:
                    continue
                if 7 * (A * A - 3 * B + b * b * (R0 * R0 - 3 * S)) > L * L:
                    continue
                if any((x + b * y) % L for x, y in zip(G, J)):
                    continue
                NE = L**3 // C
                NH = M**3 // T
                if NE % NH or NE % 49 or NH % 49 or isqrt(NE // NH) ** 2 != NE // NH:
                    continue
                m = NE // NH
                if not any(
                    r * r % m == 0 and r * r * (1 + m) % L == 0 for a, r in rows
                ):
                    continue
                out.append((Z, W, L, b, m))
    print("Signed shapes and pairs", len(Zs), out)
    assert out == [((1, 1, 1), (1, 1, 1), 14, 1, 1)]
    count = 0
    for Z, W, L, b, m in out:
        for a, r in rows:
            if r * r % m or (r * r * (1 + m)) % L:
                continue
            for _ in range(3):
                a = F.sig(a)
                p = F.mul(a, Z)
                if F.variance(p) * 7 > L**2 or F.tr(p) >= L:
                    continue
                assert p in (F.sig(Z), F.sig(F.sig(Z)))
                count += 1
    assert count == 2


def companions(K):
    """Generate orbits below K, reserving variance for the second orbit."""
    f = Field(7)
    for z, A, B, C, d, G in shapes(f, 10, None):
        for M in range((A // d + 1) * d, 1024, d):
            if M**3 >= K**3 * C:
                break
            N = M**3 // C
            if N % 49:
                continue
            a, b = M * B // C, M * M * A // C
            if (
                3 * K <= a
                or 3 * K * K - 2 * a * K + b <= 0
                or K**3 - a * K * K + b * K - N <= 0
            ):
                continue
            s = Q(M - A, M)
            R0 = Q(1, 7) - Q(A * A - 3 * B, M * M)
            if R0 < 0:
                continue
            if s * s > 4 * R0 and ((1 / s).denominator > 1 or s * s > 7 * R0):
                continue
            yield z, G, M, N, s, R0


def double():
    """Consider H < 70, then D,H < 200, in the positive center."""
    short = list(companions(70))
    assert [(z, M) for z, G, M, N, s, r in short] == [((1, 1, 1), 14), ((1, 1, 1), 21)]
    long = list(companions(200))
    assert len(long) == 6
    out = []
    for (Z, G, L, N, s, r), (W, J, M, O, t, u) in product(long, repeat=2):
        if s + t != 1 or r + u < Q(1, 7):
            continue
        if N % O or isqrt(N // O) ** 2 != N // O or L % M:
            continue
        if any((x + (L // M) * y) % L for x, y in zip(G, J)):
            continue
        out.append((Z, L, W, M))
    print("Small positive double orbits", out)
    assert out == [((1, 1, 1), 14, (1, 1, 1), 14)]


def heights():
    # Every inequality is deliberately rounded outwards.
    assert Q(2, 1) ** 2 < 31 * Q(36, 100) ** 2 and 4 < 63 * Q(253, 1000) ** 2
    for s, F in ((Q(36, 100), 31), (Q(253, 1000), 5)):
        assert 2 * s * s + 3 * (1 - s - 1 / Q(F)) ** 2 + 6 * Q(1, F**2) > 1 + s
    assert [pow(2, (p - 1) // 3, p) for p in (7, 13, 19, 31, 37, 43, 61)] == [
        4,
        3,
        7,
        1,
        26,
        1,
        47,
    ]
    t = Q(37**2 * 4**3, 9) * (Q(1, 16) - Q(1, 37))
    assert t > 345
    assert 37 * Q(570, 1000) ** 2 > 12 and 345 * Q(362, 1000) ** 2 > 45
    assert Q(23, 24) > Q(570 + 362, 1000) + Q(9, 345)
    assert 4096**3 > 12 * 75000**2
    assert 7 * Q(131, 100) ** 2 > 12 and 75000 * Q(25, 1000) ** 2 > 45
    assert Q(41, 30) - Q(9, 4096) > Q(131, 100) + Q(25, 1000) + Q(9, 75000)
    assert 9 * 19 * 67**4 < 2**32
    # n < 2^68 h^2, det(D) <= (19 n)^3 < 2^219 h^6.
    assert 2**219 * 200**6 < 3**200 and 201**6 < 3 * 200**6
    assert 19 * 2**68 * 200**2 < 2**89


def rational(c):
    """Enumerate the last primitive numerators, scales and rational codegrees."""
    cnt = scale_count = 0
    out = []
    for z, A, B, C, d, G in shapes(Field(c), 89, 1):
        cnt += 1
        for L in divisors(gcd(*G)):
            if L <= A or L % d or A % d:
                continue
            N = L**3 // C
            if N < 4 * c * c or N % (c * c) or 4 * A < L or c * (A * A - 3 * B) > L * L:
                continue
            scale_count += 1
            for fs in partitions(L // d, (L - A) // d, count=3):
                out.append((z, L, fs))
    print("Positive rational", c, cnt, scale_count, len(out))
    assert (cnt, scale_count, len(out)) == {
        7: (33, 24, 4),
        9: (20, 10, 3),
        13: (17, 4, 2),
        19: (14, 3, 0),
    }[c]
    return out


def test(f, z, L, fs):
    """Check the second rotation. Subtract and square to avoid radicals."""
    if L % 2:
        ys = (f.sig(z), f.sig(f.sig(z)))
        return any(
            f.tr(f.mul(f.mul(sub(y, z), sub(y, z)), f.adj(z))) <= 5 * L * f.norm(z)
            for y in ys
        )
    assert fs[0] != fs[2]
    c = f.c

    def choices(g):
        if g % 2:
            return (1,)
        step = 2 if fs.count(g) == 1 else 1
        b = isqrt(6 * g) // step * step
        return range(-b, b + 1, step)

    frob = f.sig if f.m % 2 == 0 else lambda x: f.sig(f.sig(x))
    assert all(t % 2 == 0 for t in sub(frob(R), f.U))
    bound = isqrt(L * L // (3 * c * c))
    C, Zadj = f.norm(z), f.adj(z)
    norms = set()
    for j, k in product(range(-bound, bound + 1), repeat=2):
        if 4 * c * c * (j * j - j * k + k * k) > L * L:
            continue
        y = add(scale(R, 2 * j), scale(f.S, 2 * k))
        u = frob(y)
        A = c * f.variance(add(scale(z, 2), u))
        B = 4 * c * f.variance(sub(z, u))
        d = 9 * L * L - A - B
        if d < 0 or d * d < 4 * A * B:
            continue
        for q in range(-L + (f.tr(y) + L) % 6, L + 1, 6):
            if (q + f.tr(z) + L) * L < 3 * f.tr(z) ** 2 + 9 * sum(
                (L // g) ** 2 for g in fs
            ):
                continue
            Y = add(y, scale(ONE, (q - f.tr(y)) // 3))
            eC = f.mul(Y, Zadj)
            if any(x % (2 * C) for x in eC):
                continue
            e = tuple(x // C for x in eC)
            norms.add((q, f.tr(f.mul(e, Y))))
    for a in product(*(choices(g) for g in fs)):
        q = L - sum(x * (L // g) for x, g in zip(a, fs))
        for k in (4, 6):
            n = k * L - sum(x * x * (L // g) for x, g in zip(a, fs))
            if (q, n) in norms:
                return True
    return False


ZERO = scale(ONE, 0)
B = (ONE, R, (0, 0, 1))


def dot(x, y):
    return sum(i * j for i, j in zip(x, y))


def tr(P):
    return tuple(zip(*P))


def matrix(P, Q):
    return tuple(tuple(dot(x, y) for y in tr(Q)) for x in P)


def cross(u, v):
    return tuple(u[i] * v[j] - u[j] * v[i] for i, j in [(1, 2), (2, 0), (0, 1)])


def inv(A, L=1):
    a, b, c = A
    d = dot(a, cross(b, c))
    W = tr((cross(b, c), cross(c, a), cross(a, b)))
    assert all(L * x % d == 0 for row in W for x in row)
    return tuple(tuple(L * x // d for x in row) for row in W)


def vectors(n, l=5):
    if n < 0:
        return
    if l == 0:
        if n == 0:
            yield ()
        return
    m = isqrt(n)
    for a in range(-m, m + 1):
        for x in vectors(n - a * a, l - 1):
            yield (a, *x)


def gram(P, V=()):
    """Enumerate signed integral columns modulo permutations and signs."""
    i = len(V)
    if i == 3:
        yield V
        return
    C = list(zip(*V)) if V else [()] * 5
    for v in vectors(P[i][i]):
        if any(not any(c) and x < 0 for c, x in zip(C, v)):
            continue
        if any(C[j] == C[j + 1] and v[j] > v[j + 1] for j in range(4)):
            continue
        if any(dot(v, u) != P[i][j] for j, u in enumerate(V)):
            continue
        yield from gram(P, (*V, v))


I = range(6)


@lru_cache(None)
def interval(m):
    k = 10**12

    def p(x):
        return x**3 - m * x * x * k - (m + 3) * x * k * k - k**3

    a, b = k, 4 * k
    assert p(a) < 0 < p(b)
    while b - a > 1:
        t = (a + b) // 2
        if p(t) < 0:
            a = t
        else:
            b = t
    return a, b, k


def sign(f, v):
    if not any(v):
        return 0
    x, y, k = interval(f.m)
    lo = hi = v[0] * k * k
    for a, b in [(v[1] * x * k, v[1] * y * k), (v[2] * x * x, v[2] * y * y)]:
        lo += min(a, b)
        hi += max(a, b)
    assert lo > 0 or hi < 0
    return 1 if lo > 0 else -1


def exactframes(c, z, L):
    """Transform the trace form and orient each dimension by exact signs."""
    f = Field(c)
    while sign(f, sub(z, f.sig(z))) > 0 or sign(f, sub(z, f.sig(f.sig(z)))) > 0:
        z = f.sig(z)
    A = [[f.tr(f.mul(z, f.mul(x, y))) for x in B] for y in B]
    P0 = list(inv(A, L))
    P0[0] = sub(P0[0], ONE)
    U, P = {
        9: (((1, -1, 1), (1, -1, 2), (0, 1, -1)), ((1, 0, 0), (0, 1, 0), (0, 0, 3))),
        13: (((1, 0, 0), (-1, 1, -1), (0, 0, 1)), ((4, 1, 0), (1, 4, 0), (0, 0, 5))),
    }[c]
    assert abs(dot(U[0], cross(U[1], U[2]))) == 1
    assert P == matrix(matrix(U, P0), tr(U))
    print("frame basis", U, "gram", P)
    for W in gram(P):
        X = []
        for u in tr(matrix(inv(U), W)):
            d = scale(u, sign(f, u))
            if sign(f, sub(d, ONE)) < 0:
                break
            if any(
                sign(f, sub(d, scale(w, t))) < 0
                for w, t in product((f.sig(d), f.sig(f.sig(d))), (-1, 1))
            ):
                break
            X.append(d)
        else:
            yield (ONE, *sorted(X))


def tensor(c, ds):
    """Take all dualities. Use three pivots and two free entries per pair."""
    f = Field(c)

    def floor(x):
        n = 0
        while sign(f, sub(x, scale(ONE, n + 1))) >= 0:
            n += 1
        return n

    m = list(map(floor, ds))
    a, b, e = next(
        (a, b, e)
        for a, b, e in combinations(I[1:], 3)
        if dot(ds[a], cross(ds[b], ds[e]))
    )
    u, v = sorted(set(I[1:]) - {a, b, e})
    det = dot(ds[a], cross(ds[b], ds[e]))
    W = inv(tr((ds[a], ds[b], ds[e])), det)

    def slices(i, j, dual):
        one = int(dual[i] == j)
        x = [one, 0, 0, 0, 0, 0]
        y = sub(f.mul(ds[i], ds[j]), scale(ONE, one))
        t = [min(m[i], m[j], r) for r in m]
        for h, k in product(range(t[u] + 1), range(t[v] + 1)):
            z = sub(sub(y, scale(ds[u], h)), scale(ds[v], k))
            w = [dot(r, z) for r in W]
            if any(q % det for q in w):
                continue
            x[u], x[v] = h, k
            x[a], x[b], x[e] = [q // det for q in w]
            if all(0 <= s <= l for s, l in zip(x, t)):
                yield tuple(x)

    perms = [p for p in permutations(I) if p[0] == 0 and tuple(ds[i] for i in p) == ds]

    def duality(dual):
        def key(i, j, k):
            a = tuple(sorted((i, j, k)))
            return min(a, tuple(sorted(dual[t] for t in a)))

        rules = {}
        for i, j in combinations_with_replacement(I, 2):
            arr = []
            for x in slices(i, j, dual):
                z = {key(i, j, k): x[k] for k in I}
                if all(z[key(i, j, k)] == x[k] for k in I):
                    arr.append(z)
            if not arr:
                return
            rules[i, j] = arr

        def extend(C, items):
            if len(items):
                nxt = []
                for arr in items:
                    ok = [z for z in arr if all(C.get(k, y) == y for k, y in z.items())]
                    if not ok:
                        return
                    nxt.append(ok)
                nxt.sort(key=len)
                for z in nxt[0]:
                    yield from extend(C | z, nxt[1:])
                return
            N = [[[C[key(i, j, dual[k])] for k in I] for j in I] for i in I]
            for i, j, k, l in product(I, repeat=4):
                if sum(N[i][j][b] * N[b][k][l] for b in I) != sum(
                    N[j][k][b] * N[i][b][l] for b in I
                ):
                    return
            yield min(
                tuple(N[i][j][k] for i, j, k in product(p, repeat=3)) for p in perms
            )

        yield from extend({}, list(rules.values()))

    return {T for d in perms if all(d[d[i]] == i for i in I) for T in duality(d)}


def canonical(t):
    """Minimize the flat array under all unit-preserving permutations."""
    return min(
        tuple(t[36 * i + 6 * j + k] for i, j, k in product((0,) + p, repeat=3))
        for p in permutations(I[1:])
    )


def compare(by_conductor, filename):
    with open(filename, encoding="utf-8") as file:
        data = json.load(file)
    dictionary = {
        canonical(tuple(x for layer in a["N"] for row in layer for x in row)): a["id"]
        for a in data
    }
    assert len(dictionary) == len(data)
    for c, ids in [(9, {"2.124", "2.140"}), (13, {"7.2274"})]:
        found = {dictionary[t] for t in by_conductor[c]}
        print("Cubic ungraded models", c, sorted(found))
        assert found == ids


def support():
    # l is unramified, l != 3. Hoshi's lists are mathematical input.
    for c, par, answers in (
        (7, (-1, 5, 12, 1259), {61}),
        (9, (0, 3, 54), {7}),
        (13, (1, 66), set()),
        (19, (2, 2389), {67}),
    ):
        assert {p for t in par for p in factors(t * t + 3 * t + 9)} - {3, c} == answers


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run Python with assertions enabled.")
    support()
    gap()
    signed()
    double()
    heights()
    left = []
    for c in (7, 9, 13, 19):
        f = Field(c)
        for z, L, fs in rational(c):
            if test(f, z, L, fs):
                left.append((c, z, L, fs))
    print("Static survivors", left)
    assert left == [(9, (0, 0, 1), 9, (9, 9, 9)), (13, (7, 5, 0), 65, (5, 5, 5))]

    by_conductor = {}
    for c, z, L, _ in left:
        dimensions = list(exactframes(c, z, L))
        assert len(set(dimensions)) == len(dimensions)
        tables = set()
        squares = []
        for ds in dimensions:
            results = tensor(c, ds)
            print(c, "dimensions", ds, "tables", len(results))
            for t in results:
                assert all(t[42 * i] == 1 for i in I)
                assert max(t) == (2 if c == 9 else 7)
                if c == 9:
                    f = Field(c)
                    smallest = [
                        i
                        for i in I[1:]
                        if all(sign(f, sub(ds[i], d)) <= 0 for d in ds[1:])
                    ]
                    assert len(smallest) == 3
                    squares.append(sum(t[43 * i] > 0 for i in smallest))
                tables.add(canonical(t))
        assert (len(dimensions), len(tables)) == ((1, 2) if c == 9 else (2, 1))
        if c == 9:
            assert sorted(squares) == [0, 3]
        by_conductor[c] = tables
    compare(by_conductor, sys.argv[1])
