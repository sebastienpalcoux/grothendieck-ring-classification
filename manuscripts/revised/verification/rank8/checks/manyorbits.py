"""Quadratic dimension, odd norm, at least two irrational pairs.

Use the two moments, including repeated pairs with multiplicity.
The search has no preset bound on codegrees or dimensions.
"""

from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from math import ceil, isqrt, prod

from integral import factors


@lru_cache(None)
def square_part(n):
    B = prod(p for p, v in factors(n) if v % 2)
    C = isqrt(n//B)
    assert n == B*C*C
    return B, C


def conductors(top):
    """Record the least r for each discriminant encountered."""
    seen = set()
    for r in range(1, top+1):
        c = square_part(r*(r+4))[0]
        if c % 8 == 5 and c not in seen:
            seen.add(c)
            yield c, r


def rays(first, top):
    """Consecutive powers of the fundamental totally positive unit."""
    a, b = 2, first+2
    while b-2 <= top:
        yield b-2, *square_part(b+2)
        a, b = b, (first+2)*b-a


def possibilities(c, first, m, count):
    def fill(t, u, x, y, budget, previous, static, moving):
        n = t+u
        if not n:
            if x == y == 0 and budget >= 0:
                yield tuple(sorted(static)), tuple(sorted(moving))
            return
        if (x <= 0 or y < 0 or x > n*previous or budget < 0
                or y < first*x and not u or y and not t):
            return
        if u:
            # Include ties. Inertness excludes a single three.
            low = 5 if 3 in static or c % 3 == 2 else 3
            for f in range(max(low, ceil(1/previous), ceil(1/x)) | 1,
                           int(n/x)+1, 2):
                yield from fill(t, u-1, x-F(1, f), y, budget, F(1, f),
                                static+(f,), moving)
        if not t:
            return
        for r, B, C in rays(first, y*n/x):
            step = c//B
            assert c == B*step and step % 2
            low = max(ceil(C/previous), ceil(C/x), ceil(r*C/y))
            high = int(n*C/x)
            for k in range((ceil(F(low, step)) | 1)*step, high+1, 2*step):
                if B*k*k < 9:
                    continue
                w = F(C, k)
                cost = F(r, r+4)*w*w
                yield from fill(t-1, u, x-w, y-r*w, budget-cost, w,
                                static, moving+((r, B, C, k),))

    yield from fill(count, 8-2*count, F(1), F(m), F(1, c), F(1), (), ())


def profiles(c, m, D):
    r, B, C, k = D
    H = B*C*k
    b_total = isqrt(r*(r+4)//c)
    assert b_total**2*c == r*(r+4) and b_total % C == 0 and H % c == 0

    def fill(n, q, x, y, z, s, t, low):
        # n entries left, q self-dual. The three Gram entries are x,y,z.
        if n == 0:
            if x == y == z == s == t == 0:
                yield ()
            return
        if (z < 0 or x*y < z*z or q*x < s*s or q*y < t*t
                or y < n or n == q and (s*s < x or t*t < y)):
            return
        weight = 1 if q else 2
        for a in range(isqrt(x//weight)+1):
            for b in range(1, isqrt(y//weight)+1):
                if (a, b) < low or (a+b) % 2 or (c == 5 and a == b == 1):
                    continue
                if q and (a > s or b > t):
                    continue
                for rest in fill(n-weight, max(0, q-1), x-weight*a*a,
                                 y-weight*b*b, z-weight*a*b, s-a if q else s,
                                 t-b if q else t, (0, 1) if q == 1 else (a, b)):
                    yield ((a, b),)+rest

    yield from fill(7, m, H-4, H//c, k*b_total//C, r, b_total, (0, 1))


def run():
    total = Counter()
    for t in (2, 3, 4):
        floor = {2: F(1, 15), 3: F(7, 15), 4: F(1)}[t]
        for m in (1, 3, 5, 7):
            possible = set()
            for c, first in conductors(int(m/floor)):
                for static, moving in possibilities(c, first, m, t):
                    possible.add((c, static, moving))
            total["spectra"] += len(possible)
            reduced = []
            for c, static, moving in sorted(possible):
                D = moving[-1]
                if D[0] == moving[-2][0] or D[0] < 2*m:
                    continue
                real = (sum(v % 2 for v in Counter(static).values())
                        + 2*sum(v % 2 for v in Counter(moving).values()))
                if real > m+1:
                    continue
                reduced.append((c, D))
            perron = sorted(set(reduced))
            print("Irrational pairs", t, "nonunit self-duals", m,
                  "spectra", len(possible), "after tests", len(reduced),
                  "dimension parameters", perron)
            total["reduced"] += len(reduced)
            for c, D in perron:
                total["profiles"] += len(list(profiles(c, m, D)))
    print("Several pairs, surviving profiles", total["profiles"])
    assert total["profiles"] == 0


if __name__ == "__main__":
    run()
