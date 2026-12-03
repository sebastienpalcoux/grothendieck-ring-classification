"""Exact conductor screens for the quartic Perron field above 10^6."""
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, product
from math import gcd, isqrt, lcm, prod


@lru_cache(None)
def factors(n):
    ans = {}
    p = 2
    while p * p <= n:
        while n % p == 0:
            ans[p] = ans.get(p, 0) + 1
            n //= p
        p += 1
    if n > 1:
        ans[n] = 1
    return ans


def discriminant(n):
    return n if n % 4 == 1 else 4*n


@lru_cache(None)
def bound(n):
    scale = 10**10
    return Fraction(scale, isqrt(scale**2*n))


def allowed(ds, short):
    total = sum(map(bound, ds))
    error = Fraction(4, 10**6)
    if short:
        return total >= Fraction(1, 2)-error
    if total >= Fraction(11, 20)-error:
        return True
    return 5 in ds and total-bound(5)+bound(10) >= Fraction(1, 2)-error


def cyclic_marks(p, e):
    # Triples store chi(-1) as an exponent of i, conductor of chi^2,
    # and whether the local component has order four.
    if p == 2:
        if e == 2:
            return [(2, 1, False)]
        if e == 3:
            return [(s, 1, False) for s in (0, 2)]
        if e == 4:
            return [(s, 8, True) for s in (0, 2) for _ in (1, 3)]
        return []
    if e != 1:
        return []
    return [((j*((p-1)//2)) % 4, p if j % 2 else 1, bool(j % 2))
            for j in (1, 2, 3) if j*(p-1) % 4 == 0]


def counts(short):
    radicals = [(discriminant(x),x) for x in range(2,1437)
                if all(e == 1 for e in factors(x).values())
                and discriminant(x) < 1437]
    bi = []
    for (a,x),(b,y) in combinations(sorted(radicals),2):
        c = discriminant(x*y//gcd(x,y)**2)
        if c > b and allowed((a,b,c),short):
            bi.append(lcm(a,b))
    cy = []
    for c in range(5,1437):
        parts = [cyclic_marks(p,e) for p,e in factors(c).items()]
        for row in product(*parts):
            if sum(par for par,_,_ in row) % 4 or not any(v for _,_,v in row):
                continue
            d = prod(q for _,q,_ in row)
            if allowed((d,c,c),short):
                cy.append(c)
    return len(bi), max(bi), len(cy)//2, max(cy)


if __name__ == '__main__':
    assert bound(5)+2*bound(1437) < Fraction(1,2)-Fraction(4,10**6)
    assert counts(True) == (230,3745,82,1435)
    assert counts(False) == (67,985,25,355)
    print("Verified quartic conductor bounds and both field counts.")
