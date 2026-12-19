"""Four rational formal codegrees and 13 <= disc(K) <= 37."""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import product, combinations_with_replacement as reps
from math import lcm, prod

from puquadratic import fundamental, info, positions, sf, trseq
from pustatic import fundamental_signed, primes, valuation
from puhigh import up
from pufinite import sizes
from threefixed import static_data

CS = (13, 17, 21, 24, 28, 29, 33, 37)
BOUND = 10**6


def limits(c, second=False):
    T = fundamental(c)
    if second:
        return Q(T*T, T*T-4)+Q(T**3-3*T+2, T**3-3*T-2)
    return Q(T+2, T-2)+Q(T*T, T*T-4)


def long_last():
    ans = []
    for c in CS:
        for f in reps(range(4, 21), 3):
            if f.count(4) > 1 or f.count(5) > 2 or (f.count(5) == 2 and c % 5 in (2, 3)):
                continue
            x = 1-sum(Q(1, y) for y in f)
            if c*(x-Q(1, 1000))**2 > limits(c):
                continue
            ans.append((c, f, 2 if c*(x-Q(1, 1000))**2 <= limits(c, True) else 1))
    print("  three smallest at last length >=1000 (2 permits m>=2)", ans)


def lengths(c, a=(), x=Q(1)):
    R = limits(c)
    if len(a) == 4:
        if c*x*x > R:
            return
        if 5 in a:
            if c % 5 in (2, 3):
                if a.count(5) != 1 or not any(g % 25 == 20 for g in a):
                    return
            elif a.count(5) == 1 and not any(g > 5 and g % 25 in (5, 20) for g in a):
                return
        yield a, x
        return
    lim = up(R/c)
    for g in range(a[-1] if a else 4, 1000):
        if x-Q(4-len(a), g) > lim:
            break
        if (g == 4 and a) or (g == 5 and a.count(5) >= 2):
            continue
        yield from lengths(c, a+(g,), x-Q(1, g))


def determinant(c, a):
    # A cubic orbit contributes square discriminant. For this test it can
    # therefore be represented by three copies of a rational row.
    F = []
    for f in sorted(set(a)):
        g = a.count(f)
        if g == 1 or f == 5:
            continue
        assert g == 2 or f in (6, 7, 8, 9) and (g == 3 or f in (6, 7))
        ds = [d for d in range(-f, f+1) if abs(d) >= 3 and fundamental_signed(d)
              and 2*f % d == 0 and (d > 0 or f % d == 0)]
        F.append([tuple((f, d) for d in z) for j in range(g//2+1) for z in reps(ds, j)])
    B = info(fundamental(c), c)[2]
    for z in product(*F):
        w = sum(z, ())
        if sf(prod(f//-d for f, d in w if d < 0)) != 1:
            continue
        if sf(prod(a)*prod(abs(d) for f, d in w)) in (1, B):
            return True
    return False


def large(c, f, x):
    h = up(Q(2, c))
    if x > h+Q(4, BOUND):
        return
    for b in static_data(f):
        if f[0] == 4 and f.count(5) == 2 and b[0]:
            continue
        z = [v/g for g, v in zip(f, b)]
        q = 1-sum(z)
        if q*q/2+2*sum(t*t for t in z) > 1 or q*q/x+sum(v*t for v, t in zip(b, z)) > 8:
            continue
        if c % 2 == 0:
            if 2*x+abs(q) > 2*h+Q(9, 1000):
                continue
        else:
            if abs(q) > h+Q(9, 1000):
                continue
            if abs(4*x+(1 if c % 8 == 5 else -1)*q) > 3*h+Q(9, 1000):
                continue
        yield c, f, tuple(str(b[i]) for i, g in enumerate(f) if g % 2 == 0)


@cache
def powers(c):
    return [(n, T, *info(T, c)) for n, T in trseq(c, 10**125)]


def scales(c, f, x):
    t = fundamental(c)
    for i, (m, T, _, _, B, C) in enumerate(powers(c)):
        if T > BOUND+1:
            break
        h = powers(c)[i+1][1]
        r, p = Q(T+2, T-2), Q(h+2, h-2)
        if c*x*x > r+p:
            break
        ma = up(p/c)
        cap = (BOUND*C)//T
        if x > ma:
            cap = min(cap, C//(x-ma))
        step = prod(j**((valuation(c, j)-valuation(B, j)+1)//2) for j in primes(c))
        a0, b0 = x.numerator, x.denominator
        for a in range(step*(1+(C//x)//step), cap+1, step):
            if (c*(p.denominator*r.numerator*(a*a0-C*b0)**2
                   +r.denominator*p.numerator*(C*b0)**2)
                    > p.numerator*r.numerator*(a*b0)**2):
                continue
            if 5 in f and valuation(a*a*B, 5) > 2:
                continue
            if 5 in f and c % 5 in (2, 3):
                if not any(Q(2*C, a) == x+Q(1, g)
                           for g in f if g % 25 == 20):
                    continue
            yield m, T, B, C, a


def spectra(c, f, x, data):
    m, t, b, M, a = data
    L = lcm(*f, a)
    W = L//a*M
    U = int(L*x)-W
    bound = (U*U*L**4+2*L*L)**2+2
    assert bound < 10**125
    for n, T, A, J, B, C in powers(c):
        if n <= m:
            continue
        if T > bound:
            break
        if C % U or L*U % A:
            continue
        k = C//U*L
        if k*k*B % c or (B == 1 and (k//a) % b):
            continue
        if c*(U*U*(T-2)*(t+2)+W*W*(t-2)*(T+2)) > L*L*(T+2)*(t+2):
            continue
        if 5 in f and valuation(B*k*k, 5) != 2:
            continue
        if any((U*(T**j-2**j)+W*(t**j-2**j)) % L for j in range(1, 5)):
            continue
        yield n, T, L, U, A


def run():
    print("Four static positions at discriminants 13 through 37")
    long_last()
    big = []
    counts = Counter()
    for c in CS:
        for f, x in lengths(c):
            if not determinant(c, f):
                continue
            counts[c, 0] += 1
            big.extend(large(c, f, x))
            for data in scales(c, f, x):
                counts[c, 1] += 1
                for n, T, L, U, A in spectra(c, f, x, data):
                    counts[c, 2] += 1
                    assert not sizes(L, U, A, tuple(positions(c, T, L, U, A))), (c, f, data, n)
    print("  at large H", big)
    print("  discriminant, lengths, scales, spectra, dimension lists")
    for c in CS:
        print("   ", c, counts[c, 0], counts[c, 1], counts[c, 2], 0)


if __name__ == "__main__":
    run()
