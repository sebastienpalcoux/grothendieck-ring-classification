"""Static rows as integer vectors. All arithmetic is rational."""

from fractions import Fraction as F
from functools import cache
from itertools import product
from math import gcd, isqrt, lcm

R = range(6)
nonunit = range(1, 6)


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


@cache
def shell(n, dim=5):
    if n < 0:
        return ()
    if not dim:
        return ((),) if not n else ()
    a = isqrt(n)
    return tuple((x,) + t for x in range(-a, a + 1) for t in shell(n - x * x, dim - 1))


def candidates(n, head, prev, keys):
    # Unit entry head, remaining entries of square sum n.  Sort tied columns.
    for tail in shell(n):
        v = (head,) + tail
        if all(keys[i] != keys[i - 1] or v[i] >= v[i - 1] for i in range(2, 6)):
            if all(dot(v, b) == 0 for b in prev):
                yield v, tuple(zip(keys, v))


def orbit(h, e, prev, keys):
    if e == 1:
        for v, o in candidates(h - 1, 1, prev, keys):
            yield (v,), o
    else:
        assert abs(e) <= h and (2 * h) % e == 0
        for b, o in candidates(2 * h // abs(e), 0, prev, keys):
            if min(b) >= 0 or max(b) <= 0:
                continue
            for a, p in candidates(2 * h - 4, 2, prev + (b,), o):
                if all((u - e * v) % 2 == 0 for u, v in zip(a, b)):
                    yield (a, b), p


def rows(he, prev=(), keys=(0,) * 6):
    if not he:
        yield ()
        return
    h, e = he[0]
    for data, o in orbit(h, e, prev, keys):
        for after in rows(he[1:], prev + data, o):
            yield ((h, e, data),) + after


def tracepair(m, i, j):
    h, e, data = m
    if isinstance(h, tuple):
        # A moving codegree (T+V*sqrt(e))/2 with norm n.
        T, V, n = h
        a, b = data
        return F(
            (a[i] * a[j] + e * b[i] * b[j]) * T - e * V * (a[i] * b[j] + b[i] * a[j]),
            4 * n,
        )
    if e == 1:
        return F(data[0][i] * data[0][j], h)
    a, b = data
    return F(a[i] * a[j] + abs(e) * b[i] * b[j], 2 * h)


def tracetriple(m, i, j, k):
    h, e, data = m
    if isinstance(h, tuple):
        T, V, n = h
        a, b = data
        u = a[i] * a[j] + e * b[i] * b[j]
        v = a[i] * b[j] + b[i] * a[j]
        return F((u * a[k] + e * v * b[k]) * T - e * V * (u * b[k] + v * a[k]), 8 * n)
    if e == 1:
        a = data[0]
        return F(a[i] * a[j] * a[k], h)
    a, b = data
    return F(
        a[i] * a[j] * a[k]
        + e * b[i] * b[j] * a[k]
        + abs(e) * (a[i] * b[j] + b[i] * a[j]) * b[k],
        4 * h,
    )


def primitive(vec):
    m = lcm(*(z.denominator for z in vec))
    v = [int(m * z) for z in vec]
    g = gcd(*v)
    return tuple(x // g for x in v)


def duality(M, H, v):
    # A negative field discriminant changes the second coefficient's sign.
    col = [
        tuple(
            (1 if e > 0 or t == 0 else -1, u[i])
            for h, e, data in M
            for t, u in enumerate(data)
        )
        + ((1, H[i]), (1, v[i]))
        for i in R
    ]
    conj = [tuple((a, a * b) for a, b in row) for row in col]
    if all(z in col for z in conj):
        return tuple(col.index(z) for z in conj)


def bezout(v):
    g, r = 0, []
    for x in v:
        h = gcd(g, x)
        j = 0 if g == h else 1 if not g else pow(x // h, -1, g // h)
        a = (h - j * x) // g if g else 0
        r = [a * y for y in r] + [j]
        g = h
    assert dot(v, r) == 1
    return r


def tensor(M, H, s, v, B, one_pair):
    z = bezout(v)
    nz = [i for i in nonunit if z[i]]

    def C(i, j, k):
        return (
            sum(tracetriple(m, i, j, k) for m in M)
            + s * H[i] * H[j] * H[k]
            + (H[i] * v[j] * v[k] + v[i] * H[j] * v[k] + v[i] * v[j] * H[k]) / B
        )

    r = -sum(z[i] * z[j] * z[k] * C(i, j, k) for i, j, k in product(nz, repeat=3)) % 1
    if one_pair and (s * B).numerator % r.denominator:
        return
    out = {}
    for i in nonunit:
        for j in range(i, 6):
            for k in nonunit:
                p = v[i] * v[j] * v[k]
                x = C(i, j, k) + r * p
                if x.denominator != 1 or (not p and x < 0):
                    return
                out[i, j, k] = out[j, i, k] = int(x)
    return r, out


def frames(orbits, s, ds, stat):
    for he in orbits:
        for M in rows(he):
            yield from recover(M, s, stat, lambda B: B / s in ds, True)


def recover(M, s, stat, admissible, one_pair):
    stat["frames"] += 1
    P = lambda i, j: int(i == j) - sum(tracepair(m, i, j) for m in M)
    H = tuple(P(i, 0) / s for i in R)
    i = next(i for i in nonunit if P(i, i) > s * H[i] ** 2)
    v = primitive([P(i, j) - s * H[i] * H[j] for j in R])
    B = dot(v, v)
    if min(v) < 0 or not admissible(B):
        return
    if any(not b and (x < 1 or x.denominator != 1) for b, x in zip(v, H)):
        return
    ones = [j for j in nonunit if not v[j] and H[j] == 1]
    if len(ones) > 1:
        return
    dual = duality(M, H, v)
    if not dual:
        return
    stat["planes"] += 1
    t = tensor(M, H, s, v, B, one_pair)
    if not t:
        return
    r, N = t
    if any(sum(N[i, j, j] for j in nonunit) == 0 for i in ones):
        return
    stat["integral"] += 1
    yield M, H, v, r, N, dual
