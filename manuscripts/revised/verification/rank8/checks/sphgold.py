"""Spherical descent, with the three pairs D, E, I and two static labels.
The second pattern has rational E and one more moving pair. No real arithmetic.
"""
from fractions import Fraction as Q
from functools import cache
from itertools import combinations_with_replacement, product
from math import isqrt
from golden import (LIMITS, chars, choices, data, degree, pairs, pos, root, tr)


def shape(f, g):
    if (f, g) in ((4, 4), (4, 5), (6, 6)):
        return False
    if f == g:
        return True
    if (f % 4 == 2) != (g % 4 == 2):
        return False
    return any(isqrt(h)**2 == h for h in (f*g, 5*f*g))


def values(f):
    if f % 2:
        return (1,)
    v = isqrt(8*f)
    return range(-v+v%2, v+1, 2)


@cache
def options(f, g):
    # On a repeated codegree take the sum, leaving the two costs relaxed.
    out = []
    if f != g:
        for i, j in product(values(f), values(g)):
            b = Q(i, f)+Q(j, g)
            cost = Q(i*i, f)+Q(j*j, g)
            mass = 2*(Q(i*i, f*f)+Q(j*j, g*g))
            if cost <= 8 and mass <= 1:
                out.append((b, cost, mass, i))
    else:
        v = 2*isqrt(4*f)
        for i in ((2,) if f % 2 else range(-v, v+1, 2)):
            b = Q(i, f)
            out.append((b, b*b*f/2, b*b, i))
    return out


def triples():
    for z in pairs(2000):
        if z[0] < 2:
            continue
        w, d, _ = data(z)
        assert w <= Q(13, 30)
        for f in range(4, 25):
            M = Q(128, 100) if f == 4 else Q(172, 100)
            if 5*(1-2*Q(1, f)-w)**2 > M*(1-d*d):
                break
            for g in range(f, 1001):
                r = 1-Q(1, f)-Q(1, g)-w
                if 5*r*r > M*(1-d*d):
                    break
                if shape(f, g):
                    yield z, f, g, r


def filters(z, f, g, r):
    w, d, _ = data(z)
    for q, b, c, _ in choices(z):
        for u, o, m, l in options(f, g):
            R = 8-c-o
            Z = 1-u-q
            if m+q*q+Z*Z/2 > 1 or Z*Z > r*R:
                continue
            for a, C in LIMITS[::-1]:
                G = C*C-(a*d+b)**2
                if G < 0 or abs(a*r+Z) > root(2*G/5)+Q(a, 500)+2*root(R/1000):
                    break
            else:
                yield q, b, l


def large():
    triples_list = list(triples())
    rest = set()
    for z, f, g, r in triples_list:
        for q, b, l in filters(z, f, g, r):
            if (f, g) == (5, 5):
                assert data(z)[0] != Q(2, 15)
                continue
            if f == 4:
                if z == (2, 10):
                    continue
                # For b_A=2 take the compression on A and the spherical sum.
                assert l == 2
                w = data(z)[0]
                for j in ((0, 1) if g % 4 == 0 else (0,)):
                    # j=1 would require 2-adic valuation two for g.
                    if j == 1 and g % 8 != 4:
                        continue
                    L = r*r/2+w*w+Q(1, 8)+Q(2, g*g)
                    assert Q(9, 2-j)*(1-r-j*(Q(1, 4)-Q(1, g)))**2+3*L-1 > 1
                continue
            assert z == (2, 10)
            rest.add((f, g, q, b))
    assert rest == {(5, 9, Q(4, 5), 0), (5, 16, Q(4, 5), 0),
                    (8, 8, Q(4, 5), 0), (8, 8, Q(1, 5), -1)}
    print("Spherical descent, E at least 2000, triples and final dyadic tests",
          len(triples_list), len(rest))


@cache
def divisors(n):
    return tuple(k for k in range(1, n+1) if n % k == 0)


def B(j):
    return 5 if j % 2 else 1


def small():
    for e in range(18):
        for k in range(2, 2000, 2):
            if e % 2 == 0 and k % 5 or chars(e)[0] >= k:
                continue
            E = degree(e, k)
            if pos((E[0]-2000, E[1])) or E == (2000, 0):
                break
            for n in range(max(3, e+1), 18):
                if chars(n)[0] >= k:
                    continue
                for q in divisors(k//2):
                    if q*B(e) % B(n):
                        continue
                    h = k//q
                    if chars(n)[1] >= h or n % 2 == 0 and h % 5:
                        continue
                    a, b = degree(n, h)
                    if not pos((a-E[0], b-E[1])):
                        continue
                    s0 = q*chars(n)[0]+chars(e)[0]
                    if s0 >= k:
                        continue
                    u, v = data((n, h))[1], data((e, k))[1]
                    if u*u+v*v >= 1:
                        continue
                    for i in range(2, n):
                        for t in divisors(k):
                            if t*B(e) % B(i) or t*chars(i)[0]+s0 >= k:
                                continue
                            m = k//t
                            if i % 2 == 0 and m % 5:
                                continue
                            if u*u+v*v+data((i, m))[1]**2 > 1:
                                continue
                            x, y = degree(i, m)
                            if pos((x-a, y-b)):
                                continue
                            r = k-s0-t*chars(i)[0]
                            for f in divisors(k):
                                if f < 4 or k//f >= r or 2*(k//f) < r or k % (r-k//f):
                                    continue
                                g = k//(r-k//f)
                                if not shape(f, g):
                                    continue
                                h0 = f*g*5**((e+n+i+1) % 2)
                                if f != g and isqrt(h0)**2 != h0:
                                    continue
                                if f == 4 and ((n-e) % 3 or q % 2 == 0):
                                    continue
                                yield ((n, h), (e, k), (i, m), f, g)


def moment(z, a):
    t = tr(z[0])
    x, y = 1, 1
    for _ in range(2, a+1):
        x, y = y, t*y-x
    return y*data(z)[0]


def moments(C):
    n, e, i, f, g = C
    return all((Q(1, f)+Q(1, g)+sum(moment(z, a) for z in (n, e, i))).denominator == 1
               for a in range(2, 7))


def ten(pp):
    for o in product(*(choices(z) for z in pp)):
        v = 1-sum(x[0] for x in o)
        if (5*v).denominator != 1 or sum(x[2] for x in o)+5*v*v > 8:
            continue
        if sum(x[0]**2 for x in o)+v*v > 1:
            continue
        if all(sum((k*data(z)[1]+x[1])**2 for z, x in zip(pp, o)) <= l*l
               for k, l in LIMITS):
            return True
    return False


def fourth():
    for k in range(10, 2000, 10):
        opts = []
        for m in divisors(k):
            for i in range(1, 18):
                if k//m % B(i) or (i % 2 == 0 and m % 5) or chars(i)[1] >= m:
                    continue
                if m >= 3:
                    opts.append((i, m, chars(i)[0]*(k//m)))
        A = {}
        for i, m, u in opts:
            A.setdefault(u, []).append((i, m))
        for n, h, s in opts:
            if n < 3 or h % 2:
                continue
            for i, m, u in opts:
                if i >= n:
                    continue
                for j, l in A.get(k-2-s-u, []):
                    if j >= n or j < 2 or (i, m) > (j, l):
                        continue
                    pp = ((n, h), (0, k), (i, m), (j, l))
                    a, b = degree(n, h)
                    if any(pos((x[0]-a, x[1]-b)) for x in
                           (degree(0, k), degree(i, m), degree(j, l))):
                        continue
                    if sum(data(z)[1]**2 for z in pp) <= 1:
                        yield pp


def run():
    assert chars(18)[0] > 2000 and chars(19)[0] > 2000
    large()
    P = list(pairs(2000))
    for z, v in combinations_with_replacement(P, 2):
        if v[0] < 2:
            continue
        r, a, _ = data(z)
        s, b, _ = data(v)
        assert a*a+b*b+5*(Q(998, 1000)-r-s)**2 > 1
    F = list(fourth())
    assert len(F) == 5
    assert all(sum(moment(z, 2) for z in pp).denominator > 1 for pp in F)
    print("Rational E and three moving pairs, short pairs and small E records", len(P), len(F))
    T = list(small())
    M = list(filter(moments, T))
    A = [c for c in M if c[-2:] != (5, 5) or data(c[2])[0] == Q(2, 15)]
    assert A == [((4, 20), (2, 20), (2, 10), 10, 10),
                 ((6, 50), (4, 50), (2, 10), 10, 10)]
    assert not ten(A[1][:3])
    print("Spherical descent, E below 2000, raw, moments, two fives test",
          len(T), len(M), len(A))


if __name__ == "__main__":
    run()
