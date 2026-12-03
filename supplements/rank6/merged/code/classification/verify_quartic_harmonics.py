"""Exact conductor and indicator certificates for non-self-dual quartic rings."""
from fractions import Fraction as Q
from functools import cache
from itertools import combinations, combinations_with_replacement, product
from math import gcd, isqrt, prod
from pathlib import Path
import sys

from sympy import discrete_log, kronecker_symbol, primitive_root

# The first branch is the distributed bundle layout; the second supports development.
if not (Path(__file__).parent / 'verify_sextic_harmonics.py').exists():
    sys.path.insert(0, str(Path(__file__).parent / 'source/classification'))
from verify_sextic_harmonics import sqrt_upper
try:
    from verify_quartic_conductors import bound, cyclic_marks, discriminant, factors
except ImportError:
    from r8_verify_quartic_conductors import bound, cyclic_marks, discriminant, factors

T = Q(1, 10**6)


def field_data():
    radicals = sorted((discriminant(n), n) for n in range(2, 1437)
                      if discriminant(n) < 1437 and max(factors(n).values()) == 1)
    for (a, n), (b, m) in combinations(radicals, 2):
        c = discriminant(n*m//gcd(n, m)**2)
        ds = (a, b, c)
        if c > b and sum(map(bound, ds)) >= Q(1, 2)-4*T:
            yield 'V', ds, tuple((d, int(kronecker_symbol(d, 2))) for d in ds)
    for c in range(5, 1437):
        if bound(5)+2*bound(c) < Q(1, 2)-4*T:
            continue
        local = []
        for p, e in factors(c).items():
            if c % 2 == 0:
                local.append([(*mark, 0) for mark in cyclic_marks(p, e)])
                continue
            log2 = int(discrete_log(p, 2, primitive_root(p)))
            local.append([((j*((p-1)//2)) % 4, p if j % 2 else 1, bool(j % 2), (j*log2) % 4)
                          for j in (1, 2, 3) if e == 1 and j*(p-1) % 4 == 0])
        for row in product(*local):
            if sum(mark[0] for mark in row) % 4 or not any(mark[2] for mark in row):
                continue
            d = prod(mark[1] for mark in row)
            chi = (1, 0, -1, 0)[sum(mark[3] for mark in row) % 4] if c % 2 else 0
            if bound(d)+2*bound(c) >= Q(1, 2)-4*T:
                yield 'C', (d, c, chi), ((d, int(kronecker_symbol(d, 2))), (c, chi), (c, chi))


@cache
def rows(f):
    return [(a, b, c, n) for n in range(isqrt(f)+1) if (f+n*n) % 4 == 0
            for a, b, c in combinations_with_replacement(range(isqrt(f)+1), 3)
            if 2+2*(a*a+b*b+c*c)+n*n == f]


def cases():
    for ty, spec, chars in field_data():
        ds = [d for d, _ in chars]
        limit = sum(map(bound, ds))+4*T
        assert limit < 1-Q(2, 100)
        for f in range(4, 100):
            if 1-Q(2, f) > limit:
                break
            if f % 4 not in (0, 3):
                continue
            odd = [p for p, e in factors(f).items() if p != 2 and e % 2]
            if any(ty == 'V' or spec[0] % p != 0 for p in odd):
                continue
            if factors(f).get(2, 0) % 2 and not all(d % 2 == 0 for d in ds):
                continue
            choices = {1+i*a+j*b+k*c for a, b, c, _ in rows(f)
                       for i, j, k in product((-1, 1), repeat=3)}
            choices = {j for j in choices if 8*j*j <= f*f}
            if f % 2:
                choices &= {1}
            if choices:
                yield (ty, spec, f), chars, max(choices)


@cache
def mode_bound(d, chi, common, r):
    if d % 2:
        peak = sqrt_upper(Q(1+r*r+2*abs(r*chi), d))
        at_one = sqrt_upper(Q(1+r*r+2*r*chi, d))
    else:
        peak = sqrt_upper(Q(max(r*r, 4), d))
        at_one = sqrt_upper(Q(r*r, d))
    slack = d*(peak-at_one)
    assert slack >= 0
    diff = abs(common-r)
    t = min(bound(d), Q(diff)/(2*slack)) if slack else bound(d)
    return peak+diff*t-slack*t*t


REFINED = {
    ('V', (5, 8, 40), 4): (2, (1, 2, 2)),
    ('V', (5, 8, 40), 16): (4, (1, 0, 0)),
    ('V', (5, 12, 60), 4): (2, (1, 2, 2)),
    ('C', (5, 15, 0), 16): (4, (1, 4, 4)),
    ('C', (5, 15, 0), 20): (5, (1, 5, 5)),
    ('C', (5, 15, 0), 36): (5, (1, 5, 5)),
    ('C', (5, 20, 0), 4): (2, (1, 2, 2)),
}


def verify():
    from collections import Counter
    profiles = {key:(chars,jmax) for key, chars, jmax in cases()}
    assert bound(5)+2*bound(1437) < Q(1,2)-4*T
    print('Integral profiles', Counter((ty, f) for ty, _, f in profiles))
    refined = set()
    for key, (chars, jmax) in profiles.items():
        f = key[-1]
        s, q = 1-Q(2,f), 1-Q(2*jmax,f)
        def upper(w, rr):
            return (sum(mode_bound(*ch, w, r) for ch, r in zip(chars, rr))
                    -w*(s-4*T)+4*(T+sqrt_upper(3*T)))
        if min(upper(w, (w, w, w)) for w in range(9)) < q:
            continue
        refined.add(key)
        w, rr = REFINED[key]
        assert upper(w, rr) < q, key
        print(key, 'upper', float(upper(w, rr)), 'lower', float(q))
    assert refined == set(REFINED)
    print('Every large non-self-dual quartic profile is excluded.')


def verify_window():
    import json
    from sympy import Matrix, Rational, zeros
    base = Path(__file__).parent
    registry = base.parent/'rank6_atlas_crosswalk.json'
    if not registry.exists():
        registry = base/'source/rank6_atlas_crosswalk.json'
    data = json.loads(registry.read_text())
    hits = []
    for row in data['modeled']+data['unresolved']:
        matrices = [Matrix(t) for t in row['N']]
        if all(t == t.T for t in matrices):
            continue
        casimir = sum((t*t.T for t in matrices), zeros(6))
        polys = casimir.charpoly().as_poly().factor_list()[1]
        roots = sorted((lo, hi, p.degree()) for p, _ in polys
                       for (lo, hi), _ in p.intervals(eps=Rational(1, 10**7)))
        assert all(hi < roots[-1][0] for _, hi, _ in roots[:-1])
        if roots[-1][-1] == 4:
            hits.append(row['id'])
    assert sorted(hits) == ['R6_4_22', 'R6_4_91']
    print('The bounded census has precisely', ', '.join(hits))


if __name__ == '__main__':
    verify()
    verify_window()
