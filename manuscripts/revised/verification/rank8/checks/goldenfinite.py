"""The bounded six rational codegrees calculation over Q(sqrt(5))."""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import product
from math import gcd, lcm, prod

from goldenlast import inert
from goldenprefix import near_five
from pufinite import products
from pumidfinite import assemble, combine, directions, heights, lengths, repeat
from pumidrows import small_orbits, splitrows
from puquadratic import sf
from pustatic import odd_test, pair, primes, valuation


def prefixes(a=(), x=Q(1)):
    if len(a) == 5:
        # A lone inert prime of valuation one might still occur on
        # a pair consisting of the fifth and sixth rows.
        if any(sum(g % p == 0 for g in a) == 1 for f in a[:-1] for p in inert(f)):
            return
        h = a[-1]
        if h >= 100 and 5 in a and not near_five(x, h, 1):
            return
        yield a, x
        return
    for f in range(a[-1] if a else 4, 2000):
        if f == 4 and a or f == 5 and a.count(5) == 2 or f % 25 == 0 and 5 in a:
            continue
        if f < 100:
            if 100000*f*x > 100000*(6-len(a))+44722*f+447214//f+1:
                break
        else:
            one = a.count(5) == 1
            if 1000*f*x > (336 if one else 391)*f+1000*(6-len(a))+(140 if one else 2550):
                break
        if f >= 500 and a[:3] == (4, 5, 5) and (len(a) == 3 or a[3] > 42):
            break
        yield from prefixes(a+(f,), x-Q(1, f))


@cache
def allowed(f):
    return frozenset(i for i, row in enumerate(heights(5)) if (row[1]-2) % f == 0)


def scales(a, x):
    h, l = a[-1], lcm(*a)
    z = int(l*x)
    mx = l*(10**6-1)
    bound = (mx**6+2*mx*mx)**2+2
    assert bound < 10**196
    base = 1
    for g in a:
        base = combine(base, sf(g))
    forced = any(all(g % p for g in a[:-1]) for p in inert(h))
    for i in sorted(frozenset.intersection(*(allowed(f) for f in a))):
        n, T, A, J, B, C = heights(5)[i]
        if T > bound:
            break
        y = combine(base, A)
        if forced:
            W = prod(f for f in set(a) if a.count(f) > 1)
            if combine(y, sf(h)) not in repeat(W*h):
                continue
            steps = (h,)
        else:
            steps = lengths(a, y, T, J)
        for k in steps:
            if k*z <= l:
                continue
            g = gcd(l, k)
            L = l*k//g
            U = (z*k-l)//g
            if (C % U or L*U % A or gcd(L//(L & -L), U) > 1 or
                    T > (U*U*L**4+2*L*L)**2+2 or 5*U*U*(T-2) > L*L*(T+2)):
                continue
            k0 = L*(C//U)
            if k0*k0*B % 5:
                continue
            if 5 in a and valuation(k0*k0*B, 5) != 2:
                continue
            yield a+(k,), 5, n, T, L, U, A, B, k0


def spectra():
    j = 0
    for a, x in prefixes():
        j += 1
        yield from scales(a, x)
    print("  prefixes", j)


def fields(r, F, nu):
    f, c, n, T, L, U, A, B, k = r
    for h in product(*(small_orbits(g, m) for g, m, x in F)):
        w = tuple((g, d) for (g, m, x), H in zip(F, h) for d in H)
        if sum(d < 0 for g, d in w) != nu.count(0)//2:
            continue
        if f.count(5) == 2 and (5, 5) not in w:
            continue
        if sf(c*B*prod(f)*prod(abs(d) for g, d in w)) != 1:
            continue
        if sf(prod(g//-d for g, d in w if d < 0)) != 1:
            continue
        if all(odd_test(c, w, p) for p in primes(L) if p > 2):
            yield h


def test(S):
    high = sorted({(f, m) for r, d, F, nu in S for f, m, x in F if m >= 3})
    print("  higher multiplicities", high)
    assert high == [(8, 3), (8, 4), (9, 4), (10, 3), (10, 4), (20, 3)]
    count = Counter()
    kept = []
    for r, d, F, nu in S:
        f = r[0]
        if f.count(9) >= 3:
            W = directions(d)+tuple(x for g, m, x in F)
            assert max(Counter(zip(*W)).values()) < 3
        if f.count(5) == 2 and f[0] == 4 and pair(nu, next(x for g, m, x in F if g == 4)):
            continue
        for h in fields(r, F, nu):
            count[0] += 1
            for y in splitrows(r, d, F, nu, h):
                count[1] += 1
                w, H = zip(*y)
                if products(r, d, w, H):
                    kept.append((r, d, nu, w, H))
    print("  field choices, frames, products", count[0], count[1], len(kept))
    print("  lengths, index, scale and orbit data",
          sorted({(r[0], r[2], r[-1], w) for r, d, nu, w, H in kept}))
    assert len(kept) == 8 and all(
        r[0] == (5, 5, 8, 8, 9, 9) and r[2] == 12 and r[-1] == 2520 and
        w == ((5, 5), (8, 1), (8, 1), (9, 1), (9, 1)) for r, d, nu, w, H in kept)
    return kept


def run():
    print("Golden field, six rational formal codegrees")
    test(assemble(spectra()))


if __name__ == "__main__":
    run()
