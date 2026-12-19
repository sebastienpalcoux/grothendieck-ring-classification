"""Recover the character rows at discriminant five from the finite spectra.
The terminal test uses neither a census nor any input table.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import isqrt

from golden import conj, degree, mul, norm, pos, root, tr
from goldenspectrum import spectra
from pufinite import positions, progression, sizes
from puquadratic import info
from pusilverend import fields, frames
from pustatic import pair


def coarse(z):
    f, m, a, n, k, L, U, W = z
    x, y = degree(m, a)
    if not pos((x-1000, y)):
        return True
    odd = sum(Q(1, g) for g in f if g % 2)
    even = sum(Q(1, g) for g in f if g % 2 == 0)
    return 4*Q(U+W, L)+1-odd-root(8*even) <= Q(217, 100)


def dimensions(rows):
    count = Counter()
    out = []
    for z in rows:
        f, m, a, n, k, L, U, W = z
        T = tr(n)
        A, J, B, C = info(T, 5)
        h = norm(degree(m, a))
        assert h % 5 == 0
        row = f+(h//5,), 5, n, T, L, U, A, B, k
        if not progression(*row):
            continue
        count[0] += 1
        V = tuple(positions(row))
        if not V or not min(v[1] for v in V) < 0 < max(v[1] for v in V):
            continue
        count[1] += 1
        if not coarse(z):
            continue
        count[2] += 1
        D = sizes(L, U, A, V)
        if D:
            out.append((z, D))
    print("  progression, both signs, sum estimate", count[0], count[1], count[2])
    print("  spectra with dimensions and lists", len(out), sum(len(v) for z, v in out))
    print("  higher repetitions", sorted({z[0] for z, _ in out if max(map(z[0].count, z[0])) >= 3}))
    return out


def axes(d):
    return (1,)+tuple((i[2]-i[3])//2 for i in d), (0,)+tuple(i[3] for i in d)


def last_pair(d, z, F):
    """Write the supplementary row in the integral basis 1, phi."""
    f, m, a, n, k, L, U, W = z
    A, B = degree(m, a)
    h = norm((A, B))
    w = Q(W, L)
    V = (U,)+tuple(x[1] for x in d)
    Y = info(tr(n), 5)[0]

    def p(i, j):
        if not i or not j:
            g = Q(V[i+j], L)
        else:
            g = Q(V[i]*V[j]+Y*d[i-1][0]*d[j-1][0], L*U)
        return int(i == j)-g-sum(Q(x[i]*x[j], pair(x, x)) for x in F[2:])

    R = [p(0, j) for j in range(8)]
    assert R[0] == w
    b = []
    for j in range(8):
        u = (w*p(j, j)-R[j]*R[j])*h/5
        if u.denominator != 1 or u < 0 or isqrt(u.numerator)**2 != u:
            return
        b.append(isqrt(u.numerator))
    i = next(j for j in range(1, 8) if b[j])
    for j, r in enumerate(b):
        v = (w*p(i, j)-R[i]*R[j])*h/5
        assert abs(v) == b[i]*r
        if v < 0:
            b[j] = -r
    for sign in (-1, 1):
        c = tuple(sign*r for r in b)
        t = tuple((v*h-(A-2*B)*x)/(2*A+B) for v, x in zip(R, c))
        if any(v.denominator != 1 for v in t):
            continue
        t = tuple(map(int, t))
        assert pair(t, t)+pair(t, c) == pair(c, c) and pair(t, t)+pair(c, c) == A
        assert 2*pair(t, c)+pair(c, c) == B
        assert all(not pair(g, t) and not pair(g, c) for g in F)
        yield t, c


def coefficients(record):
    z, w, F, t, c = record
    f, m, a, n, k, L, U, W = z
    R = degree(n, k)
    H = degree(m, a)

    def real(g, y, h, i, j, k):
        r, u = mul(conj(h), mul(mul((g[i], y[i]), (g[j], y[j])), (g[k], y[k])))
        return Q(2*r+u, norm(h))

    for i, j, k in product(range(8), repeat=3):
        value = real(*F[:2], R, i, j, k)+real(t, c, H, i, j, k)
        p = 2
        for g, h in w:
            y = F[p]
            x = y[i]*y[j]*y[k]
            if h == 1:
                value += Q(x, g)
            else:
                b = F[p+1]
                v = b[i]*b[j]*y[k]+(1 if h > 0 else -1)*(y[i]*b[j]+b[i]*y[j])*b[k]
                value += Q(2*(x+(h if h % 2 else h//4)*v), g*(8 if h % 2 else 1))
            p += 1+(h != 1)
        yield value


def full(rows):
    count = Counter()
    finals = []
    for z, V in rows:
        f, m, a, n, k, L, U, W = z
        assert max(map(f.count, f)) < 3 or f in ((4, 12, 12, 12), (6, 6, 6, 10))
        for w in fields(f, (5 if (m+n) % 2 else 1,)):
            count[0] += len(V)
            for d in V:
                for F in frames(axes(d), w):
                    count[1] += 1
                    for t, c in last_pair(d, z, F):
                        record = z, w, F, t, c
                        count[f] += 1
                        C = tuple(coefficients(record))
                        if all(h.denominator == 1 and h >= 0 for h in C):
                            finals.append((record, tuple(map(int, C))))
    print("  fields with dimensions, six rows", count[0], count[1])
    print("  full frames", sorted((f, count[f]) for f in count if isinstance(f, tuple)))
    return finals


def run():
    print("Golden field, recovery with four rational codegrees")
    result = full(dimensions(spectra()[-1]))
    print("  passing frames", len(result))
    seen = set()
    for (z, w, F, t, c), C in result:
        f, m, a, n, k, L, U, W = z
        assert n == 12 and k == 2520
        if f == (5, 5, 9, 9):
            assert (m, a) == (3, 8)
        else:
            assert f in ((5, 8, 8, 45), (8, 8, 9, 9)) and (m, a) == (6, 45)
        # Only two pairs of equal dimensions occur.
        assert F[:2] == ((1, 24, 77, 77, 104, 104, 105, 130), (0, 42, 126, 126, 168, 168, 168, 210))
        def ordered(p):
            return tuple(C[64*p[i]+8*p[j]+p[h]] for i, j, h in product(range(8), repeat=3))
        canon = min(ordered((0, 1, i, 5-i, j, 9-j, 6, 7)) for i in (2, 3) for j in (4, 5))
        if canon not in seen:
            print("  lengths, m, a and maximum", f, m, a, max(C))
            seen.add(canon)
    print("  distinct tables before the last two exclusions", len(seen))


if __name__ == "__main__":
    run()
