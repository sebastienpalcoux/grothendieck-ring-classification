"""Verify the all-heights four-fixed moment certificates with rational arithmetic."""
from fractions import Fraction as F
from itertools import combinations_with_replacement, permutations, product
from math import gcd, isqrt, lcm
from pathlib import Path
import json

import numpy as np  # object arrays contain only exact Python integers and fractions

BASE = Path(__file__).resolve().parent
PAIRS = list(combinations_with_replacement(range(5), 2))
SIGNS = (((1, 0), (1, 0)), ((-1, 0), (1, 0)))
DATA = {
    8: (2, F(707107, 10**6), F(1), F(70710, 100000)),
    12: (3, F(577351, 10**6), F(1), F(15, 26)),
    13: (13, F(277351, 10**6), F(1, 3), F(18, 65)),
}


def traces(cond, rad):
    def chi(a):
        residues = {8: (1, 7), 12: (1, 11), 13: (1, 3, 4, 9, 10, 12)}
        return 1 if a % cond in residues[cond] else -1

    def trace(order, a):
        divisor = gcd(order, a)
        order, a = order // divisor, a // divisor
        primes = [p for p in (2, 3, 13) if order % p == 0]
        phi = order
        for p in primes:
            phi = phi // p * (p - 1)
        mobius = lambda s: 0 if any(s % (p*p) == 0 for p in primes) else (-1)**sum(s % p == 0 for p in primes)
        rational = F(mobius(order), phi)
        if order % cond:
            return rational, 0
        ell = order // cond
        irrational = F(isqrt(cond//rad)*mobius(ell)*chi(a*ell), phi) if gcd(cond, ell) == 1 else 0
        return rational, irrational

    limit = 2*lcm(cond, 2)
    least_prime = 5 if cond == 12 else 3
    return sorted({tuple(tuple(scale*x for x in trace(order, j*a)) for j in (1, 2))
                   for order in range(1, limit+1) if limit % order == 0
                   for a in range(1, order+1) if gcd(order, a) == 1
                   for scale in (0, 1, F(-1, least_prime-1))})


def bernstein(fun, left, right):
    p = fun(left)
    if left == right:
        return [p]
    q = fun(right)
    return [p, 2*fun((left+right)/2) - (p+q)/2, q]


def columns(rad, g, a, Q, sign, twists, unit=0, single=False):
    s = F(sum(g)+unit, 4)-a
    w = (*g, a, Q)
    group = [(w, (s/2, Q/2))]
    if not single:
        partner = (*(sign*x for x in g), sign*a, -sign*Q)
        group.append((partner, (sign*s/2, -sign*Q/2)))
    gram = [sum(z[i]*z[j] for z, q in group) for i, j in PAIRS]
    weighted = [(sum(z[i]*q[0] for z, q in group), sum(z[i]*q[1] for z, q in group)) for i in range(5)]
    result = []
    for pair in twists:
        row = gram.copy()
        for u, v in pair:
            for b, c in weighted:
                row.extend([b*u+rad*c*v, b*v+c*u])
        result.append([F(x) for x in row])
    return np.array(result, dtype=object)


def column_enclosure(cond):
    rad, edge, outer, _ = DATA[cond]
    twists = traces(cond, rad)
    for g in product((0, 1), repeat=3):
        h = sum(g)
        for sign in ((1,) if h else (1, -1)):
            kl, kr = (F(0), edge) if sign == 1 else (edge-F(1, 10**6), outer)
            for j in range(-8, 8):
                al, ar = F(j, 8), F(j+1, 8)
                if sign == 1 and F(h, 4) <= al:
                    continue
                assert not al < F(h, 4) < ar
                orientations = (1, -1) if sign == 1 else (1 if F(h, 4) > al else -1,)
                for orient in orientations:
                    for i in range(8):
                        left, right = kl + i*(kr-kl)/8, kl + (i+1)*(kr-kl)/8
                        def at_a(a):
                            def at_k(k):
                                return columns(rad, g, a, (F(h, 4)-a)*orient*k, sign, SIGNS if h else twists)
                            return np.stack(bernstein(at_k, left, right))
                        for face in bernstein(at_a, al, ar):
                            yield from face.reshape(-1, 35)
    yield from columns(rad, (0, 0, 0), F(0), F(1), -1, twists, single=True)


def patterns(cond):
    seen = set()
    choices = [col for col in product((0, 1), repeat=4) if sum(col) == 2]
    for cols in product(choices, repeat=3):
        rows = list(zip(*cols))
        sums = list(map(sum, rows))
        v = rows[-1]
        if any(sums[i] != 2 + 2*v[i] - sum(v) for i in range(3)):
            continue
        if any(2*(rows[i][j]-rows[j][i]) != sums[i]-sums[j] for i,j in ((1,0),(2,0),(2,1))):
            continue
        h = [1 + x for x in sums]
        if cond in (8,12) and any(x % 2 for x in h):
            continue
        if cond == 13 and h != [2,2,2,4]:
            continue
        key = min(tuple(sorted((int(i!=3), *(rows[i][j] for j in p)) for i in range(4))) for p in permutations(range(3)))
        if key not in seen:
            seen.add(key)
            yield rows


def target_enclosure(cond):
    rad, edge, _, lower = DATA[cond]
    gram = np.zeros((5, 5), dtype=object)
    gram[:3,:3] = 2
    for i in range(3):
        gram[i,i] = 6
        gram[i,3] = gram[3,i] = 1
    gram[3,3], gram[4,4] = 1, F(2,rad)
    if cond == 8:
        pl, pr = F(0), F(1,72)
        groups = [list(product((F(-1,9),F(2,9)), (F(-1,30000),F(1,30000))))]
    elif cond == 12:
        pl = pr = F(1,12)
        groups = [[(x,y),(x,F(0))] for x,y in ((F(0),0),(F(2,3),0),(F(1,3),-F(1,78)),(F(1,3),F(1,78)))]
    else:
        pl = pr = F(1,9)
        groups = [list(product((F(1,9),F(7,9)), (-F(1,130),F(1,130))))]
    for pattern in patterns(cond):
        for pairs in groups:
            boxes = []
            for A2, delta in pairs:
                def at_p(p):
                    def at_lam(lam):
                        low = columns(rad, (0,0,0), p, -(F(1,4)-p)*lam, 1, SIGNS[:1], 1)[0]
                        for i, g in enumerate(pattern):
                            a = F(1+sum(g),4)-2*(p if i==3 else F(1,4))
                            low += columns(rad, g, a, F(0), 1, SIGNS[:1], 1, True)[0]
                        target = [gram[i,j] for i,j in PAIRS]
                        for j in (1,2):
                            H, pointed, a = (1,0,p) if j==1 else (4,1,A2)
                            E = (a-F(H,4))*lam+(0 if j==1 else delta)
                            for v in (pointed, pointed, pointed, a, E):
                                target.extend((v,0))
                        return np.array(target, dtype=object)-low
                    return np.stack(bernstein(at_lam, lower, edge))
                boxes.extend(np.stack(bernstein(at_p, pl, pr)).reshape(-1,35))
            yield np.array(boxes, dtype=object)


def verify(cond):
    rays = np.array(json.loads((BASE/f'verified_rays_{cond}.json').read_text()), dtype=object)
    count = 0
    for col in column_enclosure(cond):
        assert min(rays @ col) >= 0
        count += 1
    for ray, box in zip(rays, target_enclosure(cond), strict=True):
        assert max(box @ ray) < 0
    print(f'Conductor {cond}: {len(rays)} certificates, {count} column checks per certificate.', flush=True)


if __name__ == '__main__':
    import sys
    for c in map(int, sys.argv[1:] or (8,12,13)):
        verify(c)
