"""Discriminant at least forty in the positive quadratic problem.

The supplementary moving pair and the symbolic largest static codegree.
See pufinite.py for the remaining dimension planes.
"""
from fractions import Fraction as Q
from itertools import combinations_with_replacement as reps
from math import isqrt, prod

from puquadratic import fundamental_discriminant, fundamental, info, sf
from pustatic import orbits, odd_test, valuation, indicators, blocks, solve
from threefixed import static_data

K = 100000


def up(x):
    return Q(isqrt(x.numerator*10**18//x.denominator)+1, 10**9)


def moving():
    out = []
    for c in range(40, 83):
        if not fundamental_discriminant(c):
            continue
        T = fundamental(c)
        B = info(T, c)[2]
        for a in reps(range(4, 18), 4):
            if a.count(4) > 1 or a.count(5) > 2 or 5 in a and c % 5 in (2, 3):
                continue
            x = 1-sum(Q(1, g) for g in a)
            if c*x*x > Q(T+2, T-2)+Q(T*T, T*T-4):
                continue
            for w in orbits(a, c):
                Z = sf(prod(a)*prod(abs(d) for f, d in w))
                if Z in (1, B):
                    out.append((c, w, Z))
    assert out == [(40, ((4, 1), (5, 5), (8, 1)), 10)]
    x = Q(9, 40)
    assert 40*x*x > 2*Q(361, 360)
    scale = []
    for a in range(10, 32, 2):
        z = Q(2, a)
        if 40*(9*z*z/10+(x-z)**2*Q(360, 361)) <= 1:
            scale.append(a)
    assert scale == [16, 18, 20]
    print("  moving pair: discriminant, scales", out[0][0], scale)


def prefixes(a=(), x=Q(1)):
    high = up(Q(1, 40))+Q(1, K-20)
    if len(a) == 5:
        assert x > 0
        yield a, x
        return
    assert x > high
    for t in range(a[-1] if a else 4, (5-len(a))//(x-high)+1):
        if (t == 4 and a) or (t == 5 and a.count(5) == 2):
            continue
        yield from prefixes(a+(t,), x-Q(1, t))


def coarse(a, x):
    s = x-Q(1, K)
    p = Q(2, K*K)/s
    h = up(Q(8, K))
    e = 2*up(8*p)+h
    M = 2-2*s*s-4*sum(Q(1, f*f) for f in a)
    assert s > 2*p and M > 0
    Z = max(2*s-1, -2*x, -3+4*s+4*(1-x)**2/M, 3*(1-M/2)-1-x)
    for b in static_data(a):
        q = 1-sum(v/f for f, v in zip(a, b))
        if sum(v*v/f for f, v in zip(a, b)) > 8:
            continue
        if 2*sum((v/f)**2 for f, v in zip(a, b)) > 1 or q+h < Z:
            continue
        for c in range(40, 1+1//(s-2*p)**2):
            if not fundamental_discriminant(c) or 5 in a and c % 5 in (2, 3):
                continue
            u = up(Q(1, c))
            if c % 2 == 0:
                if abs(q)+2*s > 2*u+e+4*p:
                    continue
            else:
                if abs(q) > u+e or abs(4*s+(1 if c % 8 == 5 else -1)*q) > 3*u+e+8*p:
                    continue
            yield c, b, p


def fields(a, c):
    for w in orbits(a, c):
        for B in sorted({1, info(fundamental(c), c)[2]}):
            C = sf(c*B*prod(a)*prod(abs(d) for f, d in w))
            for p in (3, 7, 11):
                cap = max(valuation(f, p) for f in a)
                if not any(odd_test(c, w, p, C, e)
                           for e in range(valuation(C, p), cap+3, 2)):
                    break
            else:
                yield w
                break


def symbolic():
    raw = set()
    final = set()
    reduced = set()
    planes = set()
    for a, x in prefixes():
        for c, b, p in coarse(a, x):
            raw.add((a, c, b))
            h = up(Q(8, K))+Q(1, K)+up(8*p)+p
            for w in fields(a, c):
                reduced.add((a, c, b, w))
                for F, values in indicators(w).get(b, ()):
                    B = blocks(w, F, values)
                    if sum(abs(t) > h for g, s, t in B) > 1:
                        continue
                    if c % 8 != 1 and sum(abs(t) > h or (not t and s.denominator % 2 == 0)
                                          for g, s, t in B) > 1:
                        continue
                    final.add((a, c, tuple((g, d) for g, d in w if d != 1)))
                    if c % 5:
                        planes.add(solve(F, 1))
    print("  symbolic: prefixes, indicator records, orbit records, final types",
          len(list(prefixes())), len(raw), len(reduced), len(final))
    for a, c, d in sorted(final):
        print("   ", a, c, d)
    assert len(planes) == 2
    for V in sorted(planes):
        print("  remaining affine space", V)


def run():
    print("Positive quadratic case, discriminant at least 40")
    moving()
    symbolic()


if __name__ == "__main__":
    run()
