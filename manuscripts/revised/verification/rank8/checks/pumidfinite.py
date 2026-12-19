"""Finite spectra and dimension traces at discriminants 13 through 37.

Repeated lengths are initially kept together. An orbit of any size can
only introduce discriminant primes dividing its (repeated) length.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import product
from math import gcd, isqrt, lcm, prod

from puquadratic import info, sf, trseq
from pustatic import extend, pair, primes, valuation
from puhigh import up
from pumidmove import CS
from pufinite import positions, types, sizes

M = 10**6


def prefixes(c, a=(), x=Q(1)):
    if len(a) == 5:
        assert x > 0
        yield a, x
        return
    for t in range(a[-1] if a else 4, 1000):
        if x > Q(6-len(a), t)+up(Q(1, c)+Q(4, t*t)):
            break
        if (a and t == 4) or (t == 5 and (a.count(5) >= 2 or c % 5 in (2, 3))):
            continue
        yield from prefixes(c, a+(t,), x-Q(1, t))


@cache
def heights(c):
    return tuple((n, T, *info(T, c)) for n, T in trseq(c, 10**196))


@cache
def small(J):
    return tuple(t*t for t in range(1, 1000) if J % t == 0)


@cache
def repeat(y):
    D = [1]
    for p in primes(y):
        D += [p*d for d in D]
    return D


def combine(a, b):
    return (a*b)//gcd(a, b)**2


def lengths(a, y, T, J):
    h = a[-1]
    W = prod(f for f in set(a) if a.count(f) > 1)
    if combine(y, sf(h)) in repeat(h*W):
        yield h
    for d in repeat(W):
        Z = combine(d, y)
        if (T-2) % Z:
            continue
        for t2 in small(J):
            k = Z*t2
            if k <= h:
                continue
            if k >= M:
                break
            if not (T-2) % k:
                yield k


def scales(a, x, c):
    l = lcm(*a)
    z = int(l*x)
    mx = l*(M-1)
    bound = (mx**6+2*mx*mx)**2+2
    assert bound < 10**196
    base = sf(prod(a))
    for n, T, A, J, B, C in heights(c):
        if T > bound:
            break
        if (T-2) % l:
            continue
        for k in lengths(a, combine(base, A), T, J):
            if k*x <= 1:
                continue
            g = gcd(l, k)
            L = l*k//g
            U = (z*k-l)//g
            if (C % U or L*U % A or gcd(L//(L & -L), U) > 1 or
                    T > (U*U*L**4+2*L*L)**2+2 or c*U*U*(T-2) > L*L*(T+2)):
                continue
            k0 = L*(C//U)
            if k0*k0*B % c:
                continue
            if 5 in a and valuation(k0*k0*B, 5) != 2:
                continue
            yield a+(k,), c, n, T, L, U, A, B, k0


def spectra():
    for c in CS:
        for a, x in prefixes(c):
            if 5 in a and any(f % 25 == 0 for f in a):
                continue
            yield from scales(a, x, c)


def higher(f):
    return any(f.count(g) > 2 and not (g == 6 and f.count(g) <= 5)
               and not (g == 8 and f.count(g) <= 3) for g in f)


def directions(d):
    return (0,)+tuple(x[0] for x in d), (2,)+tuple(x[2] for x in d)


@cache
def nextrow(W, u, sq):
    return tuple(extend(W, u, sq))


def trace_frames(r, d):
    """For each distinct f, construct the sum of the rows of length f."""
    fs, _, _, _, L, U, *_ = r
    data = sorted((fs.count(f)*(f-fs.count(f)), f, fs.count(f)) for f in sorted(set(fs)))
    init = (L-U,)+tuple(-x[1] for x in d)

    def rec(W, K, data):
        _, f, b = data[0]
        if len(data) == 1:
            if all(f*z % L == 0 for z in K):
                x = tuple(f*z//L for z in K)
                if pair(x, x) == b*f and all(not pair(x, y) for y in W):
                    yield ((f, b, x),)
            return
        step = L//lcm(*(g for _, g, u in data[1:]))
        for x in nextrow(W, b, b*f):
            R = tuple(y-t*(L//f) for y, t in zip(K, x))
            if any(z % step for z in R):
                continue
            for G in rec(W+(x,), R, data[1:]):
                yield ((f, b, x),)+G
    yield from rec(directions(d), init, data)


@cache
def signs(K):
    # Zeros occur in dual pairs inside identical columns.
    groups = {}
    for j, z in enumerate(K, 1):
        groups.setdefault(z, []).append(j)

    def rec(D, u):
        if not D:
            yield tuple(u)
            return
        G = D[0]
        for i in range(0, len(G)+1, 2):
            for j in range(len(G)-i+1):
                for t, a in zip(G, [0]*i+[1]*j+[-1]*(len(G)-i-j)):
                    u[t] = a
                yield from rec(D[1:], u)
    return tuple(rec(list(groups.values()), [1]*8))


def test_signs(r, d, F):
    fs, c, n, T, L, U, A, B, k = r
    V, W = directions(d)
    X = (U,)+tuple(u[1] for u in d)
    Y = (0,)+tuple(u[3] for u in d)
    K = tuple(zip(*(V, W), *(z for g, m, z in F)))[1:]
    R = isqrt((T*T-4)//c)
    delta = U*R*2
    M0 = 2*L*(T+2)
    sg = 1 if c % 8 == 5 else -1
    for nu in signs(K):
        b = tuple(pair(nu, x) for g, m, x in F)
        if any((g % 2 and t != m) or (g == 4 and t not in (0, 2)) or
               (not g % 2 and t % 2) for t, (g, m, x) in zip(b, F)):
            continue
        x, y = pair(nu, W), pair(nu, Y)
        e = U*(x*R-(T+2)*y)
        if c % 2:
            if c*c*max(36*e*e, 9*(2*delta+sg*e)**2, 4*(4*delta+sg*e)**2) > 36*M0*M0:
                continue
        elif c*c*(2*delta+abs(e))**2 > 4*M0*M0:
            continue
        q = Q(pair(nu, X), L)
        s = Q(U, L)
        P = s*s+2*sum(Q(1, h*h) for h in fs)
        if q < max(2*s-1, -2*s, 3*P-1-s, -3+4*s+2*(1-s)**2/(1-P)):
            continue
        if q*q+2*sum(Q(t*t, m*g*g) for t, (g, m, x) in zip(b, F)) > 1:
            continue
        rem = (pair(nu, nu)-Q(pair(nu, X)**2+A*pair(nu, V)**2, U*L)
               - sum(Q(t*t, m*g) for t, (g, m, x) in zip(b, F)))
        if rem < 0 or (rem and all(g % 2 or m == 1 for g, m, x in F)):
            continue
        yield nu


def assemble(records=None):
    counts = Counter()
    out = []
    for r in spectra() if records is None else records:
        counts[0] += 1
        f, c, n, T, L, U, A, B, k = r
        if k*B % 2 or (not higher(f) and not types(f, c, B)):
            continue
        q = tuple(positions(r))
        if not any(x[1] < 0 for x in q) or not any(x[1] > 0 for x in q):
            continue
        counts[1] += 1
        for d in sizes(L, U, A, q):
            counts[2] += 1
            for F in trace_frames(r, d):
                counts[3] += 1
                for nu in test_signs(r, d, F):
                    out.append((r, d, F, nu))
    print("  spectra, both signs, dimensions, trace systems, indicators",
          *[counts[i] for i in range(4)], len(out))
    return out


def run():
    print("Quadratic, six static positions at 13 through 37, bounded lengths")
    from pumidrows import finish
    finish(assemble())


if __name__ == "__main__":
    run()
