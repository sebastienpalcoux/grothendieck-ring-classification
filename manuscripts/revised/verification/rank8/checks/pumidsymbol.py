"""Six static positions, discriminants 13 to 37: the largest two lengths.

The entries in a prefix are ordered, even at lengths repeated in one orbit.
Neither the last length nor the trace of the dimension unit is truncated.
"""
from fractions import Fraction as Q
from math import lcm, prod

from puhigh import up
from pumidmove import CS
from puquadratic import fundamental, info, sf
from pustatic import blocks, indicators, odd_test, orbits, primes, valuation
from threefixed import static_data

K = 10**6


def prefixes(c, size, bound, a=(), x=Q(1)):
    end = up(Q(1, c)+Q(4, bound**2))+Q(6-size, bound)
    if len(a) == size:
        if x <= end:
            yield a, x
        return
    last = (size-len(a))//(x-end) if x > end else 999
    for f in range(a[-1] if a else 4, min(999, last)+1):
        if (a and f == 4) or (f == 5 and (a.count(5) == 2 or c % 5 in (2, 3))):
            continue
        yield from prefixes(c, size, bound, a+(f,), x-Q(1, f))


def coarse(c, a, x, bound=K, omit_last=False):
    """Tests with one or two unspecified lengths. Optionally omit just
    the last indicator, retaining the known contribution to the mass.
    """
    r = 6-len(a)
    s = x-Q(r, bound)
    assert s > 0
    p = Q(2, bound**2)/s
    h = up(Q(8*r, bound)+(Q(8, a[-1]) if omit_last else 0))
    e = 2*up(8*p)+h
    M = 2-2*s*s-4*sum(Q(1, f*f) for f in a)
    assert M > 0
    Z = max(2*s-1, -2*x, -3+4*s+4*(1-x)**2/M, 3*(1-M/2)-1-x)
    u = up(Q(1, c))
    if s > u+2*p:
        return
    for b in static_data(a[:-1] if omit_last else a):
        q = 1-sum(y/f for y, f in zip(b, a))
        if sum(y*y/f for y, f in zip(b, a)) > 8:
            continue
        if 2*sum((y/f)**2 for y, f in zip(b, a)) > 1 or q+h < Z:
            continue
        if c % 2 == 0:
            if abs(q)+2*s > 2*u+e+4*p:
                continue
        elif abs(q) > u+e or abs(4*s+(1 if c % 8 == 5 else -1)*q) > 3*u+e+8*p:
            continue
        yield b


def first_bound():
    data = [(c, a, b) for c in CS for a, x in prefixes(c, 4, 1000)
            for b in coarse(c, a, x, 1000)]
    print("  fifth length >= 1000", [(c, a, tuple(map(str, b))) for c, a, b in data])


def fields(a, c, generator=orbits):
    for w in generator(a, c):
        for B in sorted({1, info(fundamental(c), c)[2]}):
            C = sf(c*B*prod(a)*prod(abs(d) for f, d in w))
            for p in primes(prod(a)*C):
                if p == 2:
                    continue
                hi = max(valuation(f, p) for f in a)+2
                if p == 5 and 5 in a:
                    hi = 1
                if not any(odd_test(c, w, p, C, e)
                           for e in range(valuation(C, p), hi+1, 2)):
                    break
            else:
                yield w, C


def low_rows(c, a, b, w):
    # When applying the shift test, the ordinary factors of valuation
    # one are unramified and have to pair within their collection or with k.
    if any(abs(d) == 8 and f % 8 == 4 for f, d in w):
        return True
    if c % 8 == 0 and all(f % 8 for f in a):
        if a[0] != 4 or sum(f % 4 == 0 for f in a) >= 3:
            return True
    if all(f % 4 for f in a):
        if c % 8 != 5 or any(d != 1 and f % 2 == 0 for f, d in w):
            return True
    assert all(d % 2 for f, d in w if f % 4 == 2)
    return abs(sum((y-1)/f for y, f in zip(b, a) if f % 4 == 2)) < Q(3, 1000)


def dyadic(c, w, F, t):
    G = blocks(w, F, t)
    return sum(abs(z) >= Q(3, 1000) or
               (c % 8 != 1 and not z and s.denominator % 2 == 0)
               for _, s, z in G) <= 1


def collect():
    exc, two, rows = [], set(), set()
    pre = after = tested = passed = 0
    for c in CS:
        for a, x in prefixes(c, 5, K):
            pre += 1
            if a[-1] >= 30 and a[-1] != a[-2] and not next(
                    coarse(c, a, x, omit_last=True), None):
                continue
            if any(a.count(f) > 2 and f not in (6, 8) for f in a):
                for b in coarse(c, a, x):
                    exc.append((c, a, b))
                    if c != 17:
                        assert a[0] == 4 and b[0] == 2
                        two.add(a)
                continue
            fields0 = list(fields(a, c))
            if not fields0:
                continue
            for b in coarse(c, a, x):
                if a == (4, 8, 8, 8, 8):
                    assert (b[0], sum(b[1:])) in ((0, 10), (2, 6))
                if a[0] == 4 and a.count(5) == 2 and b[0]:
                    if not any(g % 25 == 20 or (g % 25 == 5 and g > 5) for g in a):
                        continue
                for w, C in fields0:
                    after += 1
                    if not low_rows(c, a, b, w):
                        continue
                    tested += 1
                    for F, t in indicators(w).get(b, ()):
                        if not dyadic(c, w, F, t):
                            continue
                        passed += 1
                        if a[0] == 4 and b[0]:
                            two.add(a)
                        else:
                            assert all(d == 1 for f, d in w)
                            rows.add((c, a, C, F))
    assert all(a.count(7) == 3 and sum(f % 7 == 0 for f in a) == 3
               for c, a, b in exc if c == 17)
    print("  exceptional lengths", sorted(set((c, a) for c, a, b in exc)))
    print("  prefixes, ordinary tests, shift, frame records", pre, after, tested, passed)
    print("  prefixes for evaluation two", sorted(two))
    return two, rows


def short_sum(two):
    """A sum of at most two signed reciprocals with numerator two."""
    exceptional = []
    largest = 0
    for a in sorted(two):
        t = Q(1, 2)-(1-sum(Q(1, f) for f in a))
        assert t > Q(1, 5) and lcm(*a) <= 1260
        for m in range(1, 4//t+1):
            d = t-Q(2, m)
            if not d:
                exceptional.append(a)
                continue
            if d < 0:
                largest = max(largest, -1/d)
            # Closest strictly larger 2/n of the same sign as d.
            n = -((-2)//d)-1
            assert n and 2/Q(n) > d
            largest = max(largest, 1/(Q(2, n)-d))
    assert largest < K
    assert all(sum(Q(1, f) for f in a) == Q(3, 4) for a in exceptional)
    print("  finite reciprocal bound and possible constant term", largest, exceptional)


def run():
    print("Quadratic, six static positions at 13 through 37, largest length symbolic")
    first_bound()
    two, rows = collect()
    short_sum(two)
    print("  rational frames, parameter sets", len(rows), len({r[:3] for r in rows}))
    from pumidproduct import finish
    finish(rows)


if __name__ == "__main__":
    run()
