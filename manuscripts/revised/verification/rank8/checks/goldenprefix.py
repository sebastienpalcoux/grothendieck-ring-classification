"""Six rational codegrees over Q(sqrt(5)). Bound for the fifth length."""
from bisect import bisect_left
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import combinations_with_replacement

from pumidsymbol import coarse, up


@cache
def ratios():
    # Signed F_j/L_j, j=0,...,31. Include both accumulation points.
    x, y, l, m = 0, 1, 2, 1
    z = set()
    for _ in range(32):
        z.update((Q(x, l), -Q(x, l)))
        x, y, l, m = y, x+y, m, l+m
    # For j>=32 the distance from the corresponding limit is
    # at most 2 / (sqrt(5)*(phi^64-1)).
    a = Q(4472135955, 10**10)
    assert (a-Q(1, 10**10))**2 < Q(1, 5) < (a+Q(1, 10**10))**2
    assert Q(1618, 1000)**64 > 10**12
    z.update((a, -a))
    return sorted({b+c for b in z for c in z})


def near_five(x, K, r):
    """The interval for 2 sqrt(5) delta must contain a sum of ratios."""
    p = Q(2, K*K)/(x-Q(r, K))
    v = ratios()
    lo = Q(4472135954, 10**9)*(x-Q(r, K)-2*p)-Q(1, 10**9)
    hi = Q(4472135956, 10**9)*x+Q(1, 10**9)
    j = bisect_left(v, lo)
    return j < len(v) and v[j] <= hi


def extra(a, b, x, K):
    r = 6-len(a)
    s = x-Q(r, K)
    p = Q(2, K*K)/s
    h = up(Q(8*r, K))
    q = 1-sum(y/f for y, f in zip(b, a))
    e = 2*up(8*p)+h
    m = max(0, abs(q)-h)
    if (m*m+2*sum((y/f)**2 for y, f in zip(b, a)) > 1 or
            m*m/x+sum(y*y/f for y, f in zip(b, a)) > 8):
        return False
    w = up(Q(1, 5))
    if 2*s+q > 2*w+e+4*p:
        return False
    if a.count(5) == 2:
        if 4 in a and b[0] == 2:
            return False
        if 2*(s-2*p) > w and 2*(s-2*p)+q-e > w:
            return False
    if a.count(5) == 1 and 4*(s-2*p) > 3*w:
        return False
    return True


def prefixes():
    K = 2000
    for a in combinations_with_replacement(range(4, 43), 4):
        if a.count(4) > 1 or a.count(5) > 2:
            continue
        x = 1-sum(Q(1, f) for f in a)
        if x > Q(393, 1000) or (5 in a and not near_five(x, K, 2)):
            continue
        if a.count(5) == 1 and x > Q(337, 1000):
            continue
        for b in coarse(5, a, x, K):
            if extra(a, b, x, K):
                yield a, b


def run():
    data = list(prefixes())
    print("Golden field, fifth length at least 2000:", len(data), "indicator records")
    types = Counter()
    for a, b in data:
        j = a.count(6)
        if 7 in a:
            assert all(f in (7, 14) for f in a if f % 7 == 0) and a.count(14) <= 1
            assert (a.count(7)+4*a.count(14)) % 7
            types["seven"] += 1
        elif j == 1:
            assert a[0] == 4
            for f in a:
                if f != 6 and f % 4 == 2:
                    assert f in (10, 14) and b[a.index(6)] in (0, 2)
            assert all(f in (8, 9, 10) for f in a if a.count(f) > 1)
            types["one six"] += 1
        elif j >= 2:
            assert a[:3] == (4, 6, 6) or a in ((6, 6, 6, 6), (6, 6, 6, 8))
            types["several sixes"] += 1
        else:
            assert a == (4, 8, 8, 8) and b == (2, 2, 2, 2)
            types["eights"] += 1
    print("  cases", sorted(types.items()))


if __name__ == "__main__":
    run()
