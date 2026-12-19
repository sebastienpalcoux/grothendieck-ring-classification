"""Noncommutative quadratic rings with two dual pairs."""
from itertools import combinations_with_replacement, product
from math import gcd, isqrt
from fractions import Fraction


def data():
    for b in range(5, 15):
        for f in range(6, 30):
            s = Fraction(1)-Fraction(2, b)-Fraction(2, f)
            if not 0 < s <= Fraction(531, 1000):
                continue
            for r in range(1, isqrt(b)+1):
                for t in range(r+1):
                    l = r*r+t*t
                    if gcd(r, t) != 1 or b % l or f % l:
                        continue
                    n = f//l
                    z = max(i for i in range(1, isqrt(n)+1) if n % (i*i) == 0)
                    m = n//(z*z)
                    if z % 2 and m % 4 != 3:
                        continue
                    yield (b, f, r, t, m)


def rows(b, f, r, t, m, a, h):
    """a,h are the skew and imaginary coordinates of the pair."""
    l = r*r+t*t
    j = b//l*a*a
    u = f//l*h*h
    A = b*f-2*f-2*b
    for v in range(-isqrt(2*f-4), isqrt(2*f-4)+1):
        if (v*v+u) % 4:
            continue
        for tr in range(-isqrt(2*b-4), isqrt(2*b-4)+1):
            for L in range(b):
                if 2*L < tr*tr+j or (L-tr-j) % 2:
                    continue
                x = ((b-L)*f-(v*v+u)*b//2)*A-(b*v+f*tr)**2
                if x > 0 and isqrt(m*x)**2 == m*x:
                    yield v, tr, L, isqrt(m*x)


def test(d):
    b, f, r, t, m = d
    for pairs in product(rows(*d, r, t), rows(*d, t, r)):
        for sd in combinations_with_replacement(rows(*d, 0, 0), 3):
            vs, ts, ls, xs = zip(*(sd+pairs+pairs))
            if sum(ls) != 4*b-2 or sum(v*v for v in vs) != 2*f-4:
                continue
            if sum(u*u for u in ts) != 2*b-4:
                continue
            if sum(u*v for u, v in zip(ts, vs)) != -4:
                continue
            if all(sum(x*v for x, v in zip(xs, w)) == 0 for w in (ts, vs)):
                yield sd+pairs


def run():
    cases = list(data())
    hits = [(d, v) for d in cases for v in test(d)]
    print('  Imaginary pair: parameters', len(cases), 'tables', len(hits))
    survivors = set()
    for (b, f, r, t, m), v in hits:
        y = [x[3] for x in v+v[-2:]]
        W = sum((u//gcd(*y))**2 for u in y)
        s = Fraction(1)-Fraction(2, b)-Fraction(2, f)
        for c in range(5, 1+int(2*(W+4*s)/(s*s*W))):
            if c % m or not (c % 4 == 1 or c % 16 in (8, 12)):
                continue
            if s*s*W*c <= gcd(c, 2)*(W+4*s):
                survivors.add((b, f, W, c))
    print('  After projection', sorted(survivors))
    assert survivors == {(5, 20, 50, 8), (6, 8, 60, 5), (6, 8, 60, 8)}


if __name__ == '__main__':
    run()
