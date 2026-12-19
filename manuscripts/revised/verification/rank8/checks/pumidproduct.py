"""Effective product bound on a three-dimensional rational projection.

Rows are proved to be rational by pumidsymbol. Every norm and angle estimate
is replaced by a one-sided inequality over the rationals.
"""
from fractions import Fraction as Q
from functools import cache
from itertools import combinations
from math import gcd, isqrt, lcm, prod

from puquadratic import info, sf, trseq
from pustatic import pair, primes, solve, valuation


def canonical(z):
    d = gcd(*z)
    assert d
    if next(y for y in z if y) < 0:
        d = -d
    return tuple(i//d for i in z)


@cache
def coordinates(F):
    """Write v_i=(a_i t+b_i u+c_i)/M for the unit slice."""
    pivot, free, M, E = solve(F, 1)
    V = [(0, 0, M)]+[None]*7
    for i, z in zip(pivot, E):
        V[i+1] = z
    for i, z in zip(free, ((M, 0, 0), (0, M, 0))):
        V[i+1] = z
    P = tuple(tuple((i == j)-sum(Q(f[i]*f[j], pair(f, f)) for f in F)
                    for j in range(8)) for i in range(8))
    I = tuple({canonical(V[i]): i for i in range(1, 8) if P[0][i]}.values())
    return tuple(V), P, I


def det(u, v):
    return u[0]*v[1]-u[1]*v[0]


def simultaneous(V, i, j):
    """A rational integer divisible by the common ideal factor."""
    a, b = V[i], V[j]
    d = det(a, b)
    M = V[0][2]
    if not d:
        t = 0 if a[0] else 1
        return abs(Q(a[t]*b[2]-b[t]*a[2], gcd(a[t], b[t])*M).numerator)
    H = 1
    S = 0
    for v in V:
        x, y = Q(det(v, b), d), Q(det(a, v), d)
        z = (v[2]-x*a[2]-y*b[2])/M
        H = lcm(H, x.denominator, y.denominator, z.denominator)
        S += z*z
    assert (S*H**2).denominator == 1
    return int(S*H**2)


@cache
def excess(V, I):
    H = {(i, j): simultaneous(V, i, j) for i, j in combinations(I, 2)}

    def local(p):
        v = {key: valuation(g, p) for key, g in H.items()}

        @cache
        def rec(S):
            if len(S) < 2:
                return 0
            # Remove the smallest valuation, then bound the remaining excess.
            return min(v[t] for t in combinations(S, 2))+max(
                rec(tuple(j for j in S if j != i)) for i in S)
        return rec(I)
    return prod(p**local(p) for p in sorted({p for h in H.values() for p in primes(h)}))


def ceiling_root(x, n):
    i = 1
    while i**n < x:
        i *= 2
    j = i//2
    while j+1 < i:
        h = (i+j)//2
        if h**n >= x:
            i = h
        else:
            j = h
    return i


@cache
def product_bound(F, silver=False):
    V, P, I = coordinates(F)
    x = P[0][0]
    H = [y/x for y in P[0]]
    G = [[x*P[i][j]-P[0][i]*P[0][j] for j in range(8)] for i in range(8)]
    D = excess(V, I)
    r = len(I)
    if silver:
        assert r >= 4 and x >= Q(3, 14)
        assert all(Q(1, 100) < abs(H[i]) < 2 and G[i][i] > 0 for i in I)
    else:
        assert r >= 5 and x > Q(2, 25)
        assert all(Q(1, 25) < abs(H[i]) < 4 and G[i][i] > 0 for i in I)
    kb = tb = 0
    for i in I:
        # This i attains the smallest squared sine.
        m, factor = 0, Q(D*D)
        for j in I:
            J = G[i][i]*G[j][j]-G[i][j]**2
            d = lcm(*(v.denominator for v in (G[j][j], x, 2*P[0][j], P[j][j])))
            assert d <= (9072 if silver else 2520) and J >= 0
            if J:
                A = Q(1, 5)*J/G[i][i]
                m += 1
            else:
                A = Q(1, d)
            factor *= Q(3, abs(H[j]))*Q(10**7, isqrt(A*10**14//1))
        k = ceiling_root((factor*x.denominator**(r-2))**2, 2*r+m-6)
        t = ceiling_root(factor**2*k**(r-m)*x**(2*r-4), r-2)
        kb = max(kb, k)
        tb = max(tb, t)
    return kb, tb


def norm_four(c, a, C, x, B):
    if B != 1:
        return False
    if 5 in a and C % 5:
        return False
    g, b = x.numerator, x.denominator
    return not any((2*b) % p and C*g % p == 0 for p in primes(sf(c*C*g)))


@cache
def divisors(n, cap):
    """Divisors up to cap. Larger prime factors need not be determined."""
    out = [1]
    p = 2
    while p <= cap and p*p <= n:
        if n % p == 0:
            pre, u = out.copy(), 1
            while n % p == 0:
                n //= p
                u *= p
                out.extend(v*u for v in pre if v*u <= cap)
        p += 1 if p == 2 else 2
    if 1 < n <= cap:
        out.extend(v*n for v in out.copy() if v*n <= cap)
    return tuple(sorted(out))


def finish(rows):
    cases = sorted({(c, a, C) for c, a, C, F in rows})
    K = 10**13
    T0 = 10**34
    print("  rational prefixes", sorted({(c, a) for c, a, C in cases}))
    for c, a, C in cases:
        x = 1-sum(Q(1, g) for g in a)
        B = sf(c*prod(a)*C)
        assert not norm_four(c, a, C, x, B)
        for y in (1, 2, 3):
            if sf(y) != B:
                continue
            m = (4-y)*x.denominator**2
            assert all(m % (C*t*t) for t in range(1, isqrt(m//C)+1) if C*t*t >= 10**6)
    bounds = [product_bound(F) for c, a, C, F in sorted(rows)]
    kmax, tmax = map(max, zip(*bounds))
    print("  product bounds k, T", kmax, tmax)
    assert kmax < K and tmax < T0
    trials = 0
    for c, a, C in cases:
        x = 1-sum(Q(1, g) for g in a)
        B = sf(c*prod(a)*C)
        for n, T in trseq(c, T0):
            if (T-2) % lcm(*a, C):
                continue
            A, J, Y, M = info(T, c)
            if Y != B:
                continue
            for j in divisors(J, isqrt(K)):
                k = C*j*j
                if k < 10**6 or k >= K or (T-2) % k:
                    continue
                trials += 1
                assert M % (x*k-1) != 0
    print("  unit trials, integral scales", trials, 0)
