"""Compare the universal list of quadratic fields with the modeled rings."""
import json
from math import isqrt
from pathlib import Path
import sympy as sp

def fundamental(d):
    if d%4==1:
        n=d
    elif d%4==0 and d//4%4 in (2,3):
        n=d//4
    else:
        return False
    return all(n%(i*i) for i in range(2,isqrt(n)+1))

assert len([d for d in range(5,101) if fundamental(d)])==30
assert len([d for d in range(5,78) if fundamental(d)])==24
assert len([d for d in range(5,70) if fundamental(d)])==21
assert len([d for d in range(5,57) if fundamental(d)])==16
assert len([d for d in range(5,45) if fundamental(d)])==14
assert len([d for d in range(5,41) if fundamental(d)])==12
assert len([d for d in range(5,34) if fundamental(d)])==10
rings=json.loads((Path(__file__).resolve().parents[1]/"rank6_atlas_crosswalk.json").read_text())
fields={}
t=sp.Symbol("t")
for ring in rings['modeled']:
    matrices=list(map(sp.Matrix,ring['N']))
    c=sum((m*m.T for m in matrices),sp.zeros(6))
    factors=c.charpoly(t).as_poly().factor_list()[1]
    intervals=[(z,h) for h,_ in factors for z,_ in h.intervals(eps=sp.Rational(1,100000))]
    (lo,hi),factor=max(intervals,key=lambda pair:pair[0])
    assert all(r<lo for (l,r),h in intervals if (l,r,h)!=(lo,hi,factor))
    if factor.degree()==2:
        n=int(sp.prod(p for p,e in sp.factorint(factor.discriminant()).items() if e%2))
        d=n if n%4==1 else 4*n
        fields.setdefault(d,[]).append(ring['id'])
assert set(fields)=={5,8,12,13,17,21,24,29}
assert fields[29]==['R6_2_143']
assert {d:len(ids) for d,ids in fields.items()}=={5:9,8:1,12:9,13:1,17:1,21:1,24:2,29:1}
assert {d for d in range(5,34) if fundamental(d)} - {28,33} == set(fields)
print('Eight quadratic fields realized among 25 modeled quadratic rings. Sharp maximum discriminant 29.')
