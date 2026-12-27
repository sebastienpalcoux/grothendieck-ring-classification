"""The bounded calculation with six rational formal codegrees, c >= 40.

The spectrum is deduced from the reciprocal mass and the unit. The
orthogonal dimension plane is reconstructed before any static characters.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import combinations_with_replacement as reps, product
from math import gcd, isqrt, lcm, prod

from puquadratic import (dimlists, divides, fundamental_discriminant,
                         info, integral, sf, trseq, vectors)
from pustatic import frame, odd_test, orbits, pair, primes, usable, valuation
from puhigh import up, K


def prefixes(a=(), x=Q(1)):
    if len(a) == 5:
        assert x > 0
        yield a, x
        return
    for t in range(a[-1] if a else 4, 101):
        if x > Q(6-len(a), t)+up(Q(1, 40)+Q(4, t*t)):
            break
        if (t == 4 and a) or (t == 5 and a.count(5) == 2):
            continue
        yield from prefixes(a+(t,), x-Q(1, t))


def maximum(a, x):
    lo, hi = max(a[-1], 1+1//x), K-1
    while hi >= lo:
        m = (lo+hi)//2
        if (x-Q(1, m))**2 <= Q(1, 40)+Q(4, m*m):
            lo = m+1
        else:
            hi = m-1
    return hi


@cache
def heights(c):
    if not fundamental_discriminant(c):
        return ()
    return tuple((n, T, info(T, c)) for n, T in trseq(c, 10**122))


def spectra():
    for a, x in prefixes():
        if a == (4, 5, 5, 6, 6):
            # k > 60, so each orbit here is already complete.
            for w in orbits(a, 5):
                assert not any(usable(F) for F in frame(w))
            for w in orbits(a, 41):
                assert not any(usable(F) for F in frame(w))
            continue
        l = lcm(*a)
        Z = int(x*l)
        J = prod(set(f for f in a if a.count(f) > 1))
        y = sf(prod(a))
        for k in range(max(a[-1], 1+1//x), maximum(a, x)+1):
            g = gcd(k, l)
            L = l*(k//g)
            U = (Z*k-l)//g
            cmax = (L**2+4*L)//(U*U)
            if cmax < 40 or gcd(L//(L & -L), U) > 1:
                continue
            if 5 in a and L % 25 == 0:
                continue
            y0 = y*sf(k)//gcd(y, sf(k))**2
            h = J*k if k == a[-1] else J
            step = y0//gcd(y0, 2*h)
            if step > cmax:
                continue
            bound = (U*U*L**4+2*L*L)**2+2
            assert bound < 10**122
            for c in range(step*((39//step)+1), cmax+1, step):
                if 5 in a and c % 5 in (2, 3):
                    continue
                for n, T, (A, _, B, C) in heights(c):
                    if T > bound:
                        break
                    if ((T-2) % L or C % U or L*U % A
                            or h % (A*y0//gcd(A, y0)**2)):
                        continue
                    k0 = L*(C//U)
                    if k0*k0*B % c or c*U*U*(T-2) > L*L*(T+2):
                        continue
                    if 5 in a and valuation(k0*k0*B, 5) != 2:
                        continue
                    yield a+(k,), c, n, T, L, U, A, B, k0


def progression(F, c, n, T, L, U, A, B, k):
    """Largest d allowed in Delta = A*d^2, giving a step in v."""
    G = gcd(T-2, L*L, prod(F))
    if G % A or L % A:
        return 0
    d = prod(p**(valuation(G//A, p)//2) for p in primes(L))
    if U*A*d*d % L:
        return 0
    assert L % (A*d) == 0
    return L//(A*d)


def positions(row):
    F, c, n, T, L, U, A, B, k = row
    step = progression(*row)
    if not step:
        return
    J = isqrt((T-2)//A)
    Z = isqrt((T*T-4)//c)
    C, r = divmod((T+2)*L, U)
    E, s = divmod(Z*L, U)
    if r+s or not integral(C, E, c):
        return
    M = isqrt(U*(L-U))
    for v in range(step, isqrt((U*L-1)//A)+1, step):
        b, r = divmod(v*Z, J*U)
        if r:
            continue
        z = A*J*v
        if (c*b*U-z) % 2:
            continue
        for x in range((M+(c*b*U-z)//2) % U-M, M+1, U):
            h = x*x+A*v*v
            if h >= U*L or h % U:
                continue
            a = (2*x+z)//U
            if a <= 0 or (a < 2 and b*b*c <= (2-a)**2):
                continue
            if divides(a, b, C, E, c):
                yield v, x, a, b


@cache
def sizes(L, U, A, q):
    return [z for z in dimlists(L, U, A, q)
            if all((v*y+A*u*w) % U == 0 for u, v, *_ in z for w, y, *_ in z)]


@cache
def types(F, c, B):
    for_test = []
    for w in orbits(F, c):
        if sf(sf(c*B)*sf(prod(F))*sf(prod(abs(d) for f, d in w))) != 1:
            continue
        if all(odd_test(c, w, p) for p in primes(prod(F)) if p > 2):
            for_test.append(w)
    return for_test


@cache
def rows(d, n, b):
    return tuple((b,)+u for u in vectors(7, n-b*b)
                 if not sum(i*j[0] for i, j in zip(u, d))
                 and sum(i*j[2] for i, j in zip(u, d)) == -2*b)


@cache
def options(d, f, g):
    if g == 1:
        return tuple((t,) for t in rows(d, f, 1))
    a = 2 if g % 2 else 1
    return tuple((x, y) for x in rows(d, f*a*a//2, a)
                 for y in rows(d, 2*f//abs(g), 0)
                 if not pair(x, y) and (a == 1 or all((i-j) % 2 == 0
                                                       for i, j in zip(x, y))))


def frames(d, w, H=(), start=0):
    if not w:
        yield H
        return
    f, g = w[0]
    for i, b in enumerate(options(d, f, g)):
        if i < start:
            continue
        if all(not pair(x, y) for j in H for x in j for y in b):
            yield from frames(d, w[1:], H+(b,), i+1 if len(w) > 1 and w[0] == w[1] else 0)


def complete(r, d, w, H):
    """One remaining rational row is the unit column of its projector times f."""
    F, c, n, T, L, U, A, B, k = r
    if len(H) == len(w):
        yield H
        return
    assert len(H)+1 == len(w)
    f, g = w[-1]
    assert g == 1
    b = [U]+[z[1] for z in d]
    u = [Q(int(i == 0)*L-v, L) for i, v in enumerate(b)]
    for (a, t), h in zip(w, H):
        z = 1 if t == 1 or t % 2 else 2
        u = [v-Q(y*z, a) for y, v in zip(h[0], u)]
    y = tuple(f*z for z in u)
    if all(z.denominator == 1 for z in y):
        yield H+((tuple(map(int, y)),),)


def products(r, d, w, H):
    """Unit coefficients of triples of basis elements."""
    F, c, n, T, L, U, A, B, k = r
    D = ((2, 0),)+tuple(t[2:] for t in d)
    R = isqrt((T*T-4)//c)

    def coeff(i, j, k):
        a, b = D[i]
        y, z = D[j]
        p, q = D[k]
        x = a*y+c*b*z
        u = a*z+b*y
        v = Q(U*((x*p+c*u*q)*(T+2)-(x*q+p*u)*R*c), 8*L*(T+2))
        for (f, t), h in zip(w, H):
            y = h[0]
            m = y[i]*y[j]*y[k]
            if t == 1:
                v += Q(m, f)
            else:
                z = h[1]
                l = z[i]*z[j]*y[k]+z[i]*z[k]*y[j]+z[j]*z[k]*y[i]
                v += Q(2*(m+(t if t % 2 else t//4)*l), f*(8 if t % 2 else 1))
        return v

    if any(sum(coeff(i, j, 0) != 0 for j in range(8)) != 1 for i in range(8)):
        return False
    return all((v := coeff(*t)) >= 0 and v.denominator == 1 for t in reps(range(8), 3))


def indicator(r, d, w, H):
    F, c, n, T, L, U, A, B, k = r
    assert c % 2
    D = ((2, 0),)+tuple(t[2:] for t in d)
    R = isqrt((T*T-4)//c)
    neg = [h[1] for (f, t), h in zip(w, H) if t < 0]
    for u in product((1,), *[(0,) if any(h[i] for h in neg) else (1, -1)
                             for i in range(1, 8)]):
        b = tuple((pair(u, h[0]), pair(u, h[1]) if len(h) == 2 else 0) for h in H)
        if any((f % 2 and (x != (2 if t != 1 and t % 2 else 1) or y))
               or (f == 4 and x not in (0, 2)) for (f, t), (x, y) in zip(w, b)):
            continue
        x, y = (pair(u, z) for z in zip(*D))
        e = Q(U*(x*R-(T+2)*y), 2*L*(T+2))
        delta = Q(U*R, L*(T+2))
        sign = -1 if c % 8 == 1 else 1
        if c*c*max(e*e, (2*delta+sign*e)**2/4, (4*delta+sign*e)**2/9) <= 1:
            yield u


def run():
    spectrum_count = 0
    with_dimension = 0
    total = 0
    sw = set()
    orthogonal = 0
    full = 0
    remaining = Counter()
    signs = Counter()
    odd = []
    for r in spectra():
        spectrum_count += 1
        F, c, n, T, L, U, A, B, k = r
        q = tuple(positions(r))
        if not any(x[1] < 0 for x in q) or not any(x[1] > 0 for x in q):
            continue
        good = sizes(L, U, A, q)
        if not good:
            continue
        with_dimension += 1
        total += len(good)
        if k*B % 2:
            odd.append((F, c, n, len(good)))
            continue
        for w in types(F, c, B):
            sw.add((r, w))
            for d in good:
                if sum(t < 0 for f, t in w) > 7-len(set(d)):
                    continue
                if next(frames(d, tuple(t for t in w if t[0] <= 10)), None) is None:
                    continue
                orthogonal += 1
                for H in frames(d, tuple(t for t in w if t[0] <= 12)):
                    for G in complete(r, d, w, H):
                        full += 1
                        if not products(r, d, w, G):
                            continue
                        remaining[F, c, n] += 1
                        assert (c, n, T, B, k) == (105, 2, 6722, 1, 840)
                        assert (7, -7) in w
                        signs[tuple(4*a-41*b for _, _, a, b in d)] += 1
                        assert next(indicator(r, d, w, G), None) is None
    assert signs == {
        (-4, 4, 4, 0, -12, -12, 16): 12,
        (-13, 2, 2, 13, -1, 7, -14): 2,
    }
    print("  bounded: spectra, spectra with dimensions, dimensions",
          spectrum_count, with_dimension, total)
    print("  odd norm for comparison", odd)
    print("  even: orbit types, short frames feasible, complete frames",
          len(sw), orthogonal, full)
    print("  before indicators", sorted(remaining.items()))
    print("  after indicators 0")


if __name__ == "__main__":
    run()
