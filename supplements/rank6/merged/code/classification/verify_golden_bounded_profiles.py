"""Bounded-denominator and exact census checks at quadratic discriminant five."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import prod
from verify_quadratic_unit_orbits import admissible_parities

from verify_quadratic_17 import squarefree_part
from verify_quadratic_33_short import frame, line_rows, possible, triple_frames


def regular_allowed(profile):
    fields=[]
    for f,m in Counter(profile).items():
        fields.append({1} if m==1 else {1}|{
            abs(d) for d in range(-2*f,2*f+1)
            if d and (2*f)%abs(d)==0 and frame.fundamental(d)})
    return any(squarefree_part(prod(profile)*e)==squarefree_part(5*prod(ds))
               for e in (1,5) for ds in product(*fields))


def check_models():
    import json
    from pathlib import Path
    import sympy as sp

    path = Path(__file__).resolve().parents[1] / 'rank6_atlas_crosswalk.json'
    found = {}
    for ring in json.loads(path.read_text())['modeled']:
        if not ring['commutative'] or len(ring['adjoint_basis']) != 6:
            continue
        matrices = [sp.Matrix(values) for values in ring['N']]
        factors = sum((m * m.T for m in matrices), sp.zeros(6)).charpoly().as_poly().factor_list()[1]
        quadratic = [p for p, count in factors if p.degree() == 2 and count == 1]
        if len(quadratic) != 1 or sum(count for p, count in factors if p.degree() == 1) != 4:
            continue
        f = quadratic[0]
        if squarefree_part(int(f.discriminant())) == 5:
            found[ring['id']] = (tuple(map(int, f.all_coeffs())), ring['maximum_multiplicity'])
    assert found == {'R6_2_98': ((1, -80, 320), 2),
                     'R6_5_17': ((1, -45, 225), 5)}
    print('Golden commutative trivially graded one-pair models: R6_2_98 and R6_5_17.')


def run():
    from verify_golden_prefix_ledger import ledger
    ordinary,prefixes=ledger()
    data=ordinary+[p+(p[-1],) for p in prefixes]
    hits=set()
    cubic=set()
    for p in data:
        s=1-sum(F(1,f) for f in p)
        if s<F(1,15) or (s-F(2,3500))**2>F(1,5) or not regular_allowed(p):
            continue
        multiplicities=Counter(p)
        if len(multiplicities)==1:
            assert p[0] in (5,6,7)
            continue
        if max(multiplicities.values())==3:
            (f,m),(g,n)=multiplicities.most_common()
            cubic.add((f,g))
            rows=[(frame.dot(v,v),tuple(sorted(int(x) for x,y in zip(h,v) if not y)),r)
                  for _,(h,v,r) in triple_frames(f,g)]
        else:
            rows=line_rows(p)
        for Q,d,r in rows:
            if d.count(1)!=3 and possible(s,Q,5,r) and admissible_parities(s,Q,r,3):
                hits.add((p,Q,r))
    assert {pair for pair in cubic if pair[0] not in (4,5,6,8)}=={(7,4),(7,5),(9,4)}
    expected={((4,4,29,29),1450,r) for r in (F(308,625),F(317,625))}
    expected|={((4,4,38,38),646,F(2,289))}
    expected|={((4,5,11,11),891,r) for r in (F(4477,6561),F(2084,6561))}
    expected|={((5,5,8,8),28,r) for r in (F(16,49),F(33,49))}
    expected|={((5,5,11,11),253,r) for r in (F(354,529),F(175,529))}
    expected|={((4,4,5,5),2,F(0)),((4,4,8,8),4,F(0))}
    assert hits==expected
    print('2,597 bounded profiles plus 25 endpoints give seven ordinary frame profiles at discriminant five.')


if __name__=='__main__':
    check_models()
    run()
