"""Six rational codegrees in the positive quadratic case, discriminant 12."""
from collections import Counter
from fractions import Fraction as Q
from math import isqrt, lcm

from pumidsymbol import (prefixes, coarse, fields, low_rows, indicators,
                         dyadic, K)
from pumidproduct import product_bound, divisors, norm_four
from pumidfinite import assemble, prefixes as bounded, scales
from pumidrows import small_fields
from puquadratic import info, trseq


def initial():
    data = [(a, b) for a, x in prefixes(12, 4, 1000) for b in coarse(12, a, x, 1000)]
    print("  large fifth length", [(a, tuple(map(str, b))) for a, b in data])
    cnt = Counter()
    frames = set()
    exceptions = set()
    for a, x in prefixes(12, 5, K):
        cnt[0] += 1
        if a[-1] >= 30 and a[-1] != a[-2] and not next(
                coarse(12, a, x, omit_last=True), None):
            continue
        if any(a.count(f) > 2 and f not in (6, 8) for f in a):
            for b in coarse(12, a, x):
                if a.count(7) >= 3:
                    if a[-1] % 7 == 0:
                        exceptions.add(a)
                else:
                    exceptions.add(a)
            continue
        G = list(fields(a, 12))
        if not G:
            continue
        for b in coarse(12, a, x):
            for w, C in G:
                cnt[1] += 1
                if not low_rows(12, a, b, w):
                    continue
                cnt[2] += 1
                for F, t in indicators(w).get(b, ()):
                    if dyadic(12, w, F, t):
                        frames.add((a, w, C, F, t))
    print("  selected exceptional multiplicities", sorted(exceptions))
    print("  prefixes, before and after shift, distinct frames",
          cnt[0], cnt[1], cnt[2], len(frames))
    return frames


def last(frames):
    two, zero = set(), set()
    for a, w, C, F, t in frames:
        assert a[0] == 4
        if t[0] == 2:
            two.add(a)
        else:
            assert all(g == 1 for f, g in w)
            zero.add((a, C, F))
    hi = 0
    print("  prefixes for evaluation two", sorted(two))
    for a in sorted(two):
        t = Q(1, 2)-(1-sum(Q(1, f) for f in a))
        assert t > Q(1, 5) and t.denominator <= 2352 and lcm(*a) <= 5000
        for m in range(1, 4//t+1):
            d = t-Q(2, m)
            assert d
            if d < 0:
                hi = max(hi, -1/d)
            n = -((-2)//d)-1
            assert n and 2/Q(n) > d
            hi = max(hi, 1/(Q(2, n)-d))
    assert hi < K
    print("  bound from rational sums", hi)
    cases = sorted({(a, C) for a, C, F in zero})
    assert cases == [((4, 6, 6, 8, 12), 2), ((4, 6, 6, 8, 32), 3)]
    kb, tb = map(max, zip(*(product_bound(F) for a, C, F in zero)))
    print("  evaluation zero, frames and product bounds", len(zero), kb, tb)
    assert kb < 250000000 and tb < 10**21
    trials = 0
    for a, C in cases:
        x = 1-sum(Q(1, f) for f in a)
        assert 3*x.denominator**2 < K
        assert (not norm_four(12, a, C, x, 1)) or C == 3
        for n, T in trseq(12, 10**21):
            if (T-2) % lcm(*a, C):
                continue
            A, J, B, M = info(T, 12)
            assert B == 1
            for j in divisors(J, isqrt(250000000)):
                k = C*j*j
                if k < K or k >= 250000000 or (T-2) % k:
                    continue
                trials += 1
                assert M % (x*k-1) != 0
    print("  unit trials, integral scales", trials, 0)


def finite():
    S = assemble(r for a, x in bounded(12) for r in scales(a, x, 12))
    print("  indicator records by lengths", sorted(Counter(z[0][0] for z in S).items()))
    for r, d, F, nu in S:
        f = r[0]
        assert all(g in (6, 8, 12, 24) for g in f if f.count(g) >= 3)
        assert f.count(24) <= 3
        if f.count(12) >= 4:
            assert f == (4, 8, 12, 12, 12, 12) and r[7] == 1
    assert not small_fields(S)


def run():
    print("Six static positions, discriminant twelve")
    last(initial())
    finite()


if __name__ == "__main__":
    run()
