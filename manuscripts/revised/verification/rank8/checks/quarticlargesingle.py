"""Two rational lengths and one large genuine quadratic pair.

The inputs are the field and length profiles of quarticonegenuine.py.
Only integer and rational arithmetic is used.  All square roots are
enclosed outwards, using the strict upper bound of quartic.root.
"""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import prod

from quartic_field import quadratic_rays
from quarticbigpole import iw
from quarticboth import DIRS
from quarticfour import ds, factors, root, windows
from quarticlarger import ab
from quarticonegenuine import EPS, LIMIT, coarse, price, rsq


# A rational length g at evaluation t, and h at evaluation u.
def discriminant(r):
    g, t, h, u, _ = r
    x, y, _ = rsq(*r)
    c = 4*(F(t-2, g)**2 + F(u-2, h)**2)
    mu = 2*x-y
    return (3+4*mu)**2 - 12*(c+2*mu**2)


def cutoff(ph, i, r, M):
    x, y, E0 = rsq(*r)
    error = 2*root((8 - 2*(r[-1] < 0) - E0)/M)
    for l in (2, 3, 4):
        bound = price(ph, i, l, 1) - F(2*l, LIMIT) + F(2*l, M) + error
        if l*(1-x) + 1-y > bound:
            return True
    return False


def lengths(ph, i, r, norms, M):
    """Retain LIMIT <= F_+ <= M, with the local and integral row tests."""
    d = ph[i][0]
    disc = prod(ds(ph))
    g, t, h, u, _ = r
    x, y, _ = rsq(*r)
    z0 = F(3, 10)-x
    assert z0 > 0
    for v, X, Y, _ in quadratic_rays(d, M, 1):
        if v not in norms or not Y:
            continue
        for m in range(1, 1+min(2*M//X, int(X/(v*z0)))):
            T, U, N = m*X, m*Y, m*m*v
            if (2*M-T)**2 < d*U*U or (T < 2*LIMIT and (2*LIMIT-T)**2 > d*U*U):
                continue
            if (g, h) == (9, 16) and m % 2 == 0 and X % 2:
                continue
            if any(k % 2 != (disc % p == 0) for p, k in factors(m).items()
                   if p != 2 and d*X*Y % p):
                continue
            e = d % 2
            if (m*m*v*v < 2*d*d*Y*Y or T % d or N % d or T < 2*d
                    or (U-e*(T//d)) % 2 or (T-2*e*U+e*(T//d)) % 4):
                continue
            z = F(X, m*v)
            s = 1-x-z
            L = s*s + 2*z*z + F(4, g*g) + F(4, h*h)
            if s >= F(1, 4) and 2*L <= 1+s:
                yield (d, v, X, Y, m), z, s, L


@cache
def projections(ph, i):
    return [(l, n, *ab(ph, i, l, n)[:2]) for l, n in DIRS]


def indicators(ph, i, r, lengths, z, s, L, counts):
    d, v, X, Y, m = lengths
    g, t, h, u, _ = r
    x, y, E0 = rsq(*r)
    p = F(Y, m*v)
    norm = 4*(F(t, g)**2 + F(u, h)**2)
    c = 4*(F(t-2, g)**2 + F(u-2, h)**2)
    lower = max(abs(1-2*s), 3*L-1-s, 4*s-3+2*(1-s)**2/(1-L))
    gain = F(1, 6) if g*h % 3 and 2*y == 1 else 0
    two = projections(ph, i)
    three = windows(ph)[1]
    for a, j, b, q, E in iw(*lengths):
        Q = 1-y-b
        if Q < lower or Q*Q > s*(8-E-E0) or Q*Q+2*b*b+norm > 1:
            continue
        lam = 1+Q-2*s
        if lam*(3-lam) < c+2*(b-2*z)**2:
            continue
        counts['indicators'] += 1
        R = max(5*s-2*Q-2, s+(Q-1)/2+gain, 4*L-1-s-Q, 12*L-5*s-3*Q-3)
        if any(l*s+n*Q+R > F(4, 7)+cost+EPS for l, n, cost in three):
            continue
        counts['third'] += 1
        for l, n, C, H in two:
            rad = H-2*d*(l*p+n*q)**2
            if rad < 0 or abs(l*s+n*Q) > C+root(rad):
                break
        else:
            counts['retained'] += 1
            yield a, j


def bounded():
    initial = list(coarse())
    assert len(initial) == 35
    eight = Counter()
    tests = []
    for ph, i, r, norms in initial:
        K, d = ds(ph)[1], ph[i][0]
        g, t, h, u, delta = map(int, r)
        if discriminant(r) < 0:
            continue
        if (g, h) == (8, 8):
            if t != u:
                assert (K, d, t, u, delta) == (15, 5, 0, 2, 0)
                continue
            assert t == 2 and (not delta or abs(delta) == 8)
            eight[K, d] += 1
            if d == 40 or K == 20:
                assert cutoff(ph, i, r, 10**6)
            if K == 15:
                assert not delta
                tests.append((ph, i, r, norms, 2680))
            continue
        if (g, h) == (10, 10) and (t == 3 or K == 15):
            assert delta == 5 and d == 5
            continue
        if (g, h) == (12, 12):
            assert (K, d, t, u, delta) == (15, 5, 2, 4, 0)
            continue
        assert cutoff(ph, i, r, 40000)
        tests.append((ph, i, r, norms, 40000))
    assert eight == {(8, 5): 1, (8, 8): 3, (8, 40): 3, (15, 5): 1, (20, 5): 1}
    expected = [
        (8, 5, 10, 2, 10, 2, 5),
        (8, 8, 8, 2, 9, 1, 0),
        (8, 8, 8, 2, 16, 4, 0),
        (15, 5, 8, 2, 8, 2, 0),
        (15, 5, 8, 2, 32, 8, 0),
        (15, 5, 9, 1, 9, 1, 0),
        (15, 5, 9, 1, 16, 6, 0),
    ]
    assert sorted((ds(ph)[1], ph[i][0], *r) for ph, i, r, _, _ in tests) == expected
    print('Two rational lengths and a large quadratic pair')
    print('  profiles, including eights and bounded tests', len(initial), sum(eight.values()), len(tests))
    table = {
        (8, 5, 10, 10): (30, 3790, 0),
        (8, 8, 8, 9): (24, 4902, 0),
        (8, 8, 8, 16): (12, 887, 0),
        (15, 5, 8, 8): (7, 691, 62),
        (15, 5, 8, 32): (52, 2985, 0),
        (15, 5, 9, 9): (90, 14157, 0),
        (15, 5, 9, 16): (33, 1247, 2),
    }
    total, survivors = Counter(), []
    for ph, i, r, norms, M in tests:
        counts = Counter()
        g, t, h, u, delta = map(int, r)
        for args in lengths(ph, i, r, norms, M):
            counts['lengths'] += 1
            for a, j in indicators(ph, i, r, *args, counts):
                survivors.append((g, h, args[0], a, j))
        total.update(counts)
        key = ds(ph)[1], ph[i][0], g, h
        assert table[key] == (counts['lengths'], counts['indicators'], counts['retained'])
        print('  g,h, lengths, indicators, third, retained', g, h, counts['lengths'],
              counts['indicators'], counts['third'], counts['retained'])
    print('  totals', sorted(total.items()))
    assert {A for g, h, A, a, j in survivors} == {(5, 1, 18, 8, 120)}
    assert Counter((g, h) for g, h, A, a, j in survivors) == {(8, 8): 62, (9, 16): 2}
    assert [(a, j) for g, h, A, a, j in survivors if g == 9] == [(66, 30), (102, 46)]


# One dyadic column, in the coordinates P/2, (G+H)/sqrt(2), (C_++C_-)/sqrt(2).
def grid():
    pairs = []
    for i, j in product(range(-4, 5), range(-2, 3)):
        k, l = F(i, 4), F(j, 2)
        a, b = F(1, 2)-k, -l
        x = (1+b+2*a)/4 - F(1, 8) - a*a-k*k
        y = a - F(1, 4) - a*b-k*l
        z = 1 - F(1, 2) - b*b-l*l
        if min(x, z, x*z-y*y) >= 0:
            pairs.append((j, i))
    assert sorted(pairs) == [(-1, -1), (-1, 0), (-1, 1), (-1, 2), (0, 0), (0, 1), (1, 1)]


# Columns K, d, lambda, l, n, xi, theta, rho of the weight table.
WEIGHTS = """
8  5  0  3      .65   .855   .39  .82
8  5  2  3      .75   .799   .16  .64
8  5  4  3.306  1.153 1.059  .223 .588
8  8  0  2.5    .85   .666   .37  .64
8  8  2  3      1     .722   .145 .58
8  8  4  4      1.36  1.077  .2   .55
8  40 0  3      .75   .645   .13  .52
20 5  0  5.5    1.125 1.637  .55  1.54
15 5  0  2.864  .466  .8166  .313 .604
15 5  2  2.864  .767  .7757  .155 .62
15 5  4  3.8    .98   1.0825 .25  .66
"""


def vertices(d):
    """Numerators of the joint spectral vertices at conductors 5, 8 and 40."""
    if d == 5:
        dyadic = [(1, 1), (-F(1, 2), 1), (0, -1)]
        triadic = [(1, 1), (-F(1, 3), 1), (0, -F(1, 2))]
        for sign, (a, b), (j, k) in product((1, -1), dyadic, triadic):
            yield (sign*a*j, -sign*b*j, -sign*a*k)
    else:
        assert d in (8, 40)
        w = 1 if d == 40 else -1
        for s in (1, -1):
            yield (s, 0, s*w)
            yield (-F(s, 3), 0, s*w)
            yield (0, 2*s, 0)


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def other_modes(K, d, l, n, special):
    if K == 8:
        return sum(max(dot((l, n, 1), t) for t in vertices(e))*root(F(1, e))
                   for e in (5, 8, 40) if e != d)
    if K == 20:
        return 2*max(root(l*l+1), 2*n)*root(F(1, 20))
    assert K == 15
    H = max(F(3, 2), root(l*l+n*n))
    I = max(F(3, 4), root(l*l/4+n*n))
    if special:
        H = max((2*H+I)/3, (3*H+n)/4)
    return 2*H*root(F(1, 15))


def weights():
    ordinary = {0: F('.65'), 2: F('1.04'), 4: F('.777')}
    last = {0: F('.502'), 2: F('.819'), 4: F('.728')}
    for line in WEIGHTS.strip().splitlines():
        w = line.split()
        K, d, lam = map(int, w[:3])
        l, n, xi, theta, rho = map(F, w[3:])
        h = max(1-F(lam, 2), F(0))
        A, B = (l, n, 1), (-l-h, -n-h/2, -F(lam, 2))
        # This concave function on each radial interval has its minimum at an endpoint.
        checks = [dot(A, t)*k + xi - (dot(B, t)*k-rho)**2/(8*theta)
                  for t, k in product(vertices(d), (1/root(d), root(F(1, d))))]
        assert min(checks) > 0
        for j in ((0, 1) if K == 15 else (0,)):
            gain = F(1, 4) if K == 15 and not j else F(1, 6)
            top = F(3, 4) if K == 15 and not j else F(5, 6) if j else F(1)
            cost = other_modes(K, d, l, n, j)
            main = (3*l/4 + n/2 + F(3*lam, 8) + h*(F(1, 2)+gain)
                    + min(1-F(lam, 2), 0)*top - cost - xi - theta - EPS)
            def lower(f):
                return main - 2*abs(B[0])/f - 2*abs(B[1])*root(F(7, f))
            if not lam:
                assert lower(2680 if K == 15 and not j else 2000) > F('.401')
            if d != 40 and K != 20:
                assert lower(10**94) > (last if K == 15 and not j else ordinary)[lam]
    print('  dyadic grid and eleven joint spectral bounds verified')


def run():
    grid()
    weights()
    bounded()


if __name__ == '__main__':
    run()
