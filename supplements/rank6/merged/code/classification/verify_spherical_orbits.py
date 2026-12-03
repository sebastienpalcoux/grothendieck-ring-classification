"""Check all competing irrational spherical codegree orbits in the rank-six atlas."""
from functools import lru_cache
from pathlib import Path
import json
import sympy as sp

from verify_rational_dimension import field_components

x,y=sp.symbols('x y')
root=Path(__file__).resolve().parents[1]
database=json.loads((root/'rank6_atlas_crosswalk.json').read_text())


@lru_cache(None)
def integral_ratios(h,g):
    """Test integrality of every quotient of a root of h by a root of g."""
    reversed_polynomial=sum(g.nth(k)*y**k*x**(g.degree()-k) for k in range(g.degree()+1))
    quotient=sp.Poly(sp.resultant(h.as_expr().subs(x,y),reversed_polynomial,y),x).monic()
    return all(coefficient.is_Integer for coefficient in quotient.all_coeffs())


irrational_competitors=[]
for ring in database['modeled']+database['unresolved']:
    if not ring['commutative']:
        continue
    matrices=list(map(sp.Matrix,ring['N']))
    gram=sum((m*m.T for m in matrices),sp.zeros(6))
    factors=[g for g,_ in gram.charpoly(x).as_poly().factor_list()[1]]
    intervals=[(z,h) for h in factors for z,_ in h.intervals(eps=sp.Rational(1,10**6))]
    (lo,hi),perron=max(intervals,key=lambda p:p[0][0])
    assert all(b<lo or (a,b,h)==(lo,hi,perron) for (a,b),h in intervals)
    if perron.degree()==1:
        continue
    for h in factors:
        if h==perron or h.degree()==1 or not all(integral_ratios(h,g) for g in factors):
            continue
        # The zero eigenspace of h(G) is the entire rational codegree component.
        operator=sp.zeros(6)
        for coefficient in h.all_coeffs():
            operator=operator*gram+coefficient*sp.eye(6)
        orbit=field_components(matrices,operator,0,ring['dual'],perron.degree())
        if orbit:
            irrational_competitors.append((ring['id'],h,orbit))
assert not irrational_competitors
print('No competing irrational spherical codegree orbit on the finite list.')
