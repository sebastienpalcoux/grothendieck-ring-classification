"""One moving pair. Enumeration up through static character fields."""

from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import combinations_with_replacement, product
from math import gcd, isqrt, lcm, prod

from arith import (
    B1,
    divisors,
    factors,
    fundamental,
    isq,
    pell,
    qlower,
    qupper,
    trace,
    uroot,
)

if not __debug__:
    raise RuntimeError("Run without -O. The checks use assertions.")


K0 = 1600
fields = [c for c in range(5, 481) if fundamental(c)]


def coarse(tail):
    # In the tail the last denominator k >= K0 is replaced by two endpoints.
    for a, b, h in combinations_with_replacement(range(4, 41), 3):
        if a > 8:
            continue
        s0 = 1 - F(1, a) - F(1, b) - F(1, h)
        if s0 - F(1, h) > uroot(F(1, 5) + F(4, h * h)):
            continue
        for k in [K0] if tail else range(h, K0):
            f = a, b, h, k
            s = s0 - F(1, k)
            if s <= 0:
                continue
            if s * s > F(1, 5) + F(4, k * k):
                break
            S = s0 if tail else s
            L = k if tail else lcm(*f)
            if not tail and 4 % gcd(L, int(L * s) ** 2):
                continue
            top = (1 + 4 * s) // (s * s)
            if s * s > F(4, L * L):
                top = min(top, 1 // (s * s - F(4, L * L)))
            if top < 5:
                continue
            cost = s * s + 2 * sum(F(1, t * t) for t in (f[:3] if tail else f))
            if 1 - S > 2 * (1 - cost):
                continue
            q = qlower(s, S, cost)
            if f[:3] == (4, 5, 5) and k > 5:
                q = max(q, F(1, 10) - uroot(F(6, k)))
            for c in fields:
                if c > top:
                    break
                if a == b == 4 and h <= 7 and k >= 128 and c % 8 != 1:
                    q0 = 1 - {4: F(1, 2), 5: F(1, 5), 6: F(2, 3), 7: F(1, 7)}[h]
                    if q0 - uroot(F(6, k)) > qupper(s, c, 1 / (L * L * s - 2 / s)):
                        continue
                D0 = max((1 + isqrt(c)) / S, L * L * s - 2 / s)
                if q > qupper(s, c, 1 / D0):
                    continue
                yield f, c, s, L, q


@cache
def factors_of_fields(h, m):
    # Enumerate one list of orbit discriminants per repeated codegree.
    if not m:
        return [()]
    out = [(1,) + a for a in factors_of_fields(h, m - 1)]
    if m >= 2:
        for e in divisors(2 * h):
            if 1 < e <= h:
                for d in (e, -e):
                    if fundamental(d) and (d > 0 or h % e == 0):
                        out.extend(
                            (d,) + a
                            for a in factors_of_fields(h, m - 2)
                            if not a or abs(a[0]) >= e
                        )
    if m >= 3:
        assert h <= 10
        assert m == 3 or h <= 8
        if h in (7, 9):
            out.append((h * h,) if m == 3 else (1, h * h))
    if m == 4:
        assert h in (5, 6)
        out.append((125,) if h == 5 else (144,))
    return sorted(set(out))


@cache
def period(T, p, a, b):
    # Full period of the trace recurrence modulo p^max(a,b).
    u, v, m = p**a, p**b, p ** max(a, b)
    x, y = 2 % m, T % m
    match = []
    while True:
        match.append((x - 2) % u == 0 and (x + 2) % v == 0)
        x, y = y, (T * y - x) % m
        if x == 2 % m and y == T % m:
            break
    if not any(match):
        return
    d = len(match) // sum(match)
    assert d * sum(match) == len(match)
    r = match.index(True)
    assert all(t == (i % d == r) for i, t in enumerate(match))
    return r, d


def progression(T, L, A, parity):
    r, m = parity, 2
    minus, plus = dict(factors(L)), dict(factors(A * A))
    for p in sorted(minus.keys() | plus.keys()):
        z = period(T, p, minus.get(p, 0), plus.get(p, 0))
        if not z:
            return
        a, d = z
        g = gcd(m, d)
        if (a - r) % g:
            return
        i = (a - r) // g * pow(m // g, -1, d // g) % (d // g)
        r, m = r + i * m, lcm(m, d)
    return r or m, m


def spectra(stat):
    assert not list(coarse(True))
    for f, c, s, L, q in coarse(False):
        stat["coarse"] += 1
        A = int(L * s)
        for parity in (0, 1):
            bn = B1(c) if parity else 1
            ds = tuple(
                z
                for z in divisors(gcd(L * L, prod(f)))
                if A * z % L == 0
                and isq(z * c * bn)
                and not (s * z == 1 and s >= F(1, 5))
            )
            if not ds:
                continue
            r = progression(pell(c), L, A, parity)
            if not r:
                continue
            n, m = r
            T = trace(c, min(n, 12))
            if c * A * A * (T - 2) > L * L * (T + 2) or q > qupper(s, c, s / T):
                continue
            sizes = sorted(Counter(f).items())
            orbits = [
                tuple((h, e) for (h, _), a in zip(sizes, y) for e in a)
                for y in product(*(factors_of_fields(h, t) for h, t in sizes))
                if isq(abs(prod(f) * ds[0] * prod(prod(v) for v in y)))
            ]
            if orbits:
                # All higher-degree possibilities fail the squareclass test.
                assert all(abs(d) <= h for row in orbits for h, d in row)
                stat["spectra"] += 1
                stat["fields"] += len(orbits)
                yield f, c, s, r, ds, orbits


if __name__ == "__main__":
    stats = Counter()
    rows = list(spectra(stats))
    print(stats)
    print("Maximum static denominator", max(r[0][-1] for r in rows))
    print(
        "Nonquadratic",
        [
            (f, c, r, o)
            for f, c, s, r, ds, o in rows
            if any(abs(d) > h for row in o for h, d in row)
        ],
    )
