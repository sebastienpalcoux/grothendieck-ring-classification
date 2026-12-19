"""Six static codegrees at discriminant eight."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import isqrt, lcm, prod

from pumidsymbol import prefixes, coarse, fields, low_rows, indicators, dyadic, K
from pumidproduct import product_bound, divisors, norm_four
from pumidfinite import assemble, prefixes as bounded, scales
from pumidrows import small_orbits, small_fields
from puquadratic import info, trseq, sf


def two_large():
    found = set()
    for a, x in prefixes(8, 4, 1000):
        for b in coarse(8, a, x, 1000):
            found.add(a)
            if a.count(7) >= 2 and 6 not in a:
                assert b[0] == 2 and (8 not in a or b[-1] == 2)
            if a == (4, 6, 7, 10):
                assert 5*b[1]+3*b[3] != 8
            if a == (4, 6, 6, 12) and b[1] == 1:
                assert (b[0], b[-1]) in ((0, 6), (0, 8), (2, 0), (2, 2), (2, 4))
    print("  large fifth length", sorted(found))


def two_at_four(a, x):
    t = Q(1, 2)-x
    assert t > Q(145, 1000) and lcm(*a) < 500000
    # If both signed entries are rational the larger is 1/8.
    assert not any(t < Q(1, 8)+Q(1, 8*j) <= t+Q(1, K) for j in range(1, 8))
    # Otherwise the square of the denominator bounds the absolute norm.
    return 2*max(abs(x-Q(1, 4))*K-1, 0)**2 <= 4*(1+t.denominator**2)


def wide(a, c):
    for h in product(*(small_orbits(g, a.count(g)) for g in sorted(set(a)))):
        w = tuple((g, d) for g, block in zip(sorted(set(a)), h) for d in block)
        if sf(prod(g//-d for g, d in w if d < 0)) == 1:
            yield w


def exceptions(a, b):
    # Multiplicity >= 3 at a length other than six or eight.
    if 10 in a or a[:4] == (4, 7, 7, 7) and a[-1] % 5 == 0 and a[-1] % 25:
        return False
    if a[:4] == (4, 7, 7, 7) and a[-1] != 7:
        if a[-1] % 4 or (a[-1]+4-2*b[-1]) % 8:
            return False
        assert a[-1] == 16
    return True


def long_frames():
    cnt = Counter()
    two, exc, keep = set(), set(), set()
    for a, x in prefixes(8, 5, K):
        cnt[0] += 1
        if a[-1] >= 30 and a[-1] != a[-2] and not next(
                coarse(8, a, x, omit_last=True), None):
            continue
        special = any(a.count(f) > 2 and f not in (6, 8) for f in a)
        G = None if special else list(fields(a, 8))
        if not special and not G:
            continue
        for b in coarse(8, a, x):
            if a[0] == 4 and b[0] == 2:
                if not two_at_four(a, x):
                    continue
                two.add(a)
            if special:
                if not exceptions(a, b):
                    continue
                exc.add(a)
                if G is None:
                    G = list(fields(a, 8, wide))
            for w, C in G:
                cnt[1] += 1
                if not low_rows(8, a, b, w):
                    continue
                cnt[2] += 1
                for F, t in indicators(w).get(b, ()):
                    if dyadic(8, w, F, t):
                        assert a[0] != 4 or not t[0]
                        keep.add((a, w, C, F))
    print("  evaluation two", sorted(two))
    print("  repeated lengths, special prefixes", sorted(exc))
    print("  prefixes, shifts before and after, frames",
          cnt[0], cnt[1], cnt[2], len(keep))
    print("  prefixes with frames", sorted(set(a for a, w, C, F in keep)))
    return keep


def plane_checks(rows):
    cases = set()
    estimates = []
    for a, w, C, F in sorted(rows):
        x = 1-sum(Q(1, f) for f in a)
        B = sf(8*C*prod(a)*prod(abs(d) for f, d in w))
        cases.add((a, C, B))
        assert not norm_four(8, a, C, x, B)
        for Y in (1, 2, 3):
            if sf(Y) != B:
                continue
            m = (4-Y)*x.denominator**2
            assert all(m % (C*i*i) for i in range(1, isqrt(m//C)+1) if C*i*i >= K)
        estimates.append(product_bound(F, silver=True))
    kb, tb = map(max, zip(*estimates))
    print("  parameter sets and product bounds", len(cases), kb, tb)
    assert kb < 2*10**17 and tb < 10**48
    trials = 0
    for a, C, B in sorted(cases):
        x = 1-sum(Q(1, t) for t in a)
        for n, T in trseq(8, 10**48):
            if (T-2) % lcm(*a, C):
                continue
            A, J, Y, M = info(T, 8)
            if B != Y:
                continue
            for d in divisors(J, 5*10**8):
                k = C*d*d
                if k > 2*10**17 or k < K or (T-2) % k:
                    continue
                trials += 1
                assert M % (x*k-1)
    print("  unit trials, integral scales", trials, 0)


def finite():
    S = assemble(r for a, x in bounded(8) for r in scales(a, x, 8))
    print("  indicator records by lengths", sorted(Counter(z[0][0] for z in S).items()))
    for r, d, F, nu in S:
        f = r[0]
        assert all(g in (6, 7, 8, 10, 12, 14, 16, 48) for g in f if f.count(g) >= 3)
        assert all(g in (7, 12) for g in f if f.count(g) >= 4)
        if f.count(12) >= 4:
            assert f == (4, 12, 12, 12, 12, 16) and r[7] == 1
        if f.count(7) >= 3 or f.count(14) >= 3:
            assert r[2] == 3 and r[-1] == (70 if f.count(7) == 6 else 28)
    assert not small_fields(S)


def run():
    print("Six static positions, discriminant eight")
    two_large()
    plane_checks(long_frames())
    finite()


if __name__ == "__main__":
    run()
