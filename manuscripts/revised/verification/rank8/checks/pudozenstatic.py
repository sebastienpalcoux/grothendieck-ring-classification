"""Six rational codegrees in the positive quadratic case, discriminant 12."""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from math import isqrt, lcm

from pumidsymbol import (prefixes, coarse, fields, low_rows, indicators,
                         dyadic, K)
from pumidproduct import product_bound, divisors, norm_four
from pumidfinite import (higher, positions, prefixes as bounded, scales,
                         sizes, trace_frames, types)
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


@cache
def matrices(d):
    # Each entry (a,b) represents a+b*sqrt(3).
    D = ((1,0),)+d
    X = min(range(1,8),key=D.__getitem__)
    a,b = D[X]
    M = [[0]*8 for _ in range(8)]
    M[0][X] = M[X][0] = 1

    def row(i):
        if i==8:
            yield tuple(map(tuple,M))
            return
        u,v = D[i]
        x,y = a*u+3*b*v,a*v+b*u
        for j in range(i):
            x -= M[i][j]*D[j][0]
            y -= M[i][j]*D[j][1]
        if x>=0 and y>=0:
            yield from fill(i,i,x,y)

    def fill(i,j,x,y):
        if j==8:
            if x==y==0:
                yield from row(i+1)
            return
        u,v = D[j]
        assert u>0 and v>0
        for m in range(min(x//u,y//v)+1):
            M[i][j] = M[j][i] = m
            yield from fill(i,j+1,x-m*u,y-m*v)

    return X,tuple(row(1))


def finite():
    # Same dimension and trace tests as pumidfinite.assemble().
    cnt = Counter()
    dims = set()
    for a,x in bounded(12):
        for r in scales(a,x,12):
            cnt[0] += 1
            f,c,n,T,L,U,A,B,k = r
            if k*B%2 or (not higher(f) and not types(f,c,B)):
                continue
            q = tuple(positions(r))
            if not any(z[1]<0 for z in q) or not any(z[1]>0 for z in q):
                continue
            cnt[1] += 1
            for d in sizes(L,U,A,q):
                cnt[2] += 1
                for F in trace_frames(r,d):
                    cnt[3] += 1
                    assert all(w%2==0 for u,v,w,b in d)
                    D = tuple((w//2,b) for u,v,w,b in d)
                    dims.add(tuple(sorted(D)))
                    X,mats = matrices(D)
                    if mats:
                        cnt[4] += 1
                    for M in mats:
                        cnt[5] += 1
                        if all(sum(s*t*h for s,row in zip(R,M) for t,h in zip(R,row))==g*R[X]
                               for g,m,R in F):
                            cnt[6] += 1
    print("  spectra, both signs, dimensions, trace systems",*[cnt[i] for i in range(4)])
    print("  distinct dimension lists with trace systems",len(dims))
    print("  trace systems admitting a symmetric matrix",cnt[4])
    print("  matrix choices, after idempotents",cnt[5],cnt[6])
    assert cnt[6]==0


def run():
    print("Six static positions, discriminant twelve")
    last(initial())
    finite()


if __name__ == "__main__":
    run()
