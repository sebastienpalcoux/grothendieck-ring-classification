"""Exact rank-three arithmetic and the catalogue check for a free involution."""
from itertools import product
from math import isqrt
from pathlib import Path
import json

import sympy as sp


def cubic_rows(bound, signed, cost_condition):
    rows = []
    z = sp.Symbol('z')
    for k, ell in product(range(1, bound+1), repeat=2):
        for m, n in product(range(-bound if signed else 0, bound+1), repeat=2):
            key = k, ell, m, n
            if key > (ell,k,n,m) or k*k + ell*ell != 1 + ell*m + k*n:
                continue
            x = sp.Matrix([[0,1,0],[1,m,k],[0,k,ell]])
            y = sp.Matrix([[0,0,1],[0,k,ell],[1,ell,n]])
            H = sp.eye(3) + x*x + y*y
            polynomial = H.charpoly(z).as_poly()
            disc = polynomial.discriminant()
            if not polynomial.is_irreducible or disc <= 0 or isqrt(disc)**2 != disc:
                continue
            norm, trace = H.det(), H.trace()
            if cost_condition and 7*(norm-3*trace) > norm:
                continue
            rows.append((key,trace,norm))
    return rows


def number_invertibles_and_fixed_points(table):
    unit = [1] + [0]*(len(table)-1)
    invertibles = [i for i, rows in enumerate(table)
                   if any(row == unit for row in rows)]
    if len(invertibles) != 2:
        return len(invertibles), None
    g = next(i for i in invertibles if i != 0)
    return len(invertibles), sum(row[i] for i,row in enumerate(table[g]))


def main():
    expected = [((1,1,0,1),14,49)]
    assert cubic_rows(5,False,False) == expected
    assert cubic_rows(3,True,True) == expected

    root = Path(__file__).resolve().parent
    if not (root / 'classified_rank6_tables.json').exists():
        root = root.parent
    classified = json.loads((root / 'classified_rank6_tables.json').read_text())['rings']
    weak = [r for r in classified if r['name'] == 'Z[S3]' or r['sector'] in ('integral','strictly weakly integral')]
    assert len(weak) == 21, sorted({r['sector'] for r in classified})
    assert all(number_invertibles_and_fixed_points(r['N']) != (2,0) for r in weak)
    atlas = json.loads((root / 'rank6_atlas_crosswalk.json').read_text())
    free = [r['id'] for r in atlas['modeled']+atlas['unresolved']
            if number_invertibles_and_fixed_points(r['N']) == (2,0)]
    assert set(free) == {'R6_1_23','R6_1_24'}
    print('Cubic field and four Fourier costs checked; the two free involution tensors are', *free)


if __name__ == '__main__':
    main()
