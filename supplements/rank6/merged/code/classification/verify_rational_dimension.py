"""Test every possible integer spherical global dimension on the known rank-six tensors."""
import json
from pathlib import Path
import sympy as sp

root=Path(__file__).resolve().parents[1]
database=json.loads((root/'rank6_atlas_crosswalk.json').read_text())
x=sp.Symbol('x')

def integral_quotients(E,factors):
    # The roots of X^d h(E/X)/h(0) are E/f for the roots f of h.
    return all(all((E**j*h.nth(j))%h.TC()==0 for j in range(1,h.degree()+1))
               for h in factors)

def field_components(matrices, gram, E, dual, degree):
    basis=sp.Matrix.hstack(*(gram-E*sp.eye(6)).nullspace())
    left=(basis.T*basis).inv()*basis.T
    mult=[left*m*basis for m in matrices]
    # Use a separating rational linear combination in the etale algebra.
    for k in range(2,40):
        a=sum((k**i*m for i,m in enumerate(mult)),sp.zeros(basis.cols))
        polynomial=a.charpoly(x).as_poly()
        if polynomial.is_sqf: break
    assert polynomial.is_sqf
    results=[]
    for q,_ in polynomial.factor_list()[1]:
        if q.degree()%degree: continue
        G=sp.zeros(a.rows)
        for v in q.all_coeffs():
            G=G*a+v*sp.eye(a.rows)
        orbit=sp.Matrix.hstack(*G.nullspace())
        assert orbit.cols==q.degree()
        if not all(any(m*orbit) and (m-mult[dual[i]])*orbit==sp.zeros(a.rows,orbit.cols)
                   for i,m in enumerate(mult)):continue
        results.append(q.degree())
    return tuple(results)

allowed={}
for key in ('modeled','unresolved'):
 for ring in database[key]:
    if not ring['commutative']:continue
    matrices=[sp.Matrix(t) for t in ring['N']]
    gram=sum((m*m.T for m in matrices),sp.zeros(6))
    factors=[f for f,_ in gram.charpoly(x).as_poly().factor_list()[1]]
    intervals=[(z,h) for h in factors for z,_ in h.intervals(eps=sp.Rational(1,10**6))]
    (lo,hi),perron=max(intervals,key=lambda a:a[0][0])
    assert all(r<lo for (l,r),h in intervals if (l,r,h)!=(lo,hi,perron))
    if perron.degree()==1:continue
    for h in factors:
        if h.degree()>1:continue
        E=-h.TC()
        if not integral_quotients(E,factors):continue
        components=field_components(matrices,gram,E,ring['dual'],perron.degree())
        if components:allowed[ring['id']]=(E,components)
assert allowed=={'R6_2_40':(12,(2,)), 'R6_2_97':(12,(2,)), 'R6_2_124':(9,(3,))}
print('Three non-weakly-integral rings with an eligible rational spherical codegree. Two at 12 and one at 9.')
