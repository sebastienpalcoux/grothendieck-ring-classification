"""Check the odd-exponent table and the first undecided dimension exactly."""
from pathlib import Path
import json
import sympy as sp

root=Path(__file__).resolve().parents[1]
data=json.loads((root/'rank6_atlas_crosswalk.json').read_text())
x=sp.Symbol('x')
ids={2:{'R6_1_11','R6_1_15','R6_2_143','R6_2_144','R6_5_17'},
     3:{'R6_2_124','R6_2_140','R6_7_2274'},4:{'R6_4_629'},6:{'R6_1_34','R6_1_38'}}
expected=set.union(*ids.values())
records=[]
for group in ('modeled','unresolved'):
    for row in data[group]:
        mats=[sp.Matrix(v) for v in row['N']]
        casimir=sum((a*a.T for a in mats),sp.zeros(6))
        factors=casimir.charpoly(x).as_poly().factor_list()[1]
        intervals=[(bounds,f) for f,_ in factors for bounds,_ in f.intervals(eps=sp.Rational(1,10**8))]
        (lo,hi),f=max(intervals,key=lambda e:e[0][0])
        assert all(v[1]<=lo for v,g in intervals if v[0]!=lo or g!=f)
        records.append((row['id'],group,lo,hi,f,row['maximum_multiplicity']))
modeled=[r for r in records if r[1]=="modeled"]
assert len(modeled)==57 and max(r[5] for r in modeled)==7
assert {r[0] for r in modeled if r[5]==7}=={"R6_7_572","R6_7_2274"}
odd=[r for r in records if r[4].TC()%2]
assert {r[0] for r in odd}==expected and all(r[1]=='modeled' and r[0] in ids[r[4].degree()] for r in odd)
top=max(odd,key=lambda r:r[2])
assert top[0]=='R6_7_2274' and max(r[3] for r in odd if r!=top)<top[2]
assert top[4].as_expr()==x**3-585*x**2+8450*x-21125 and top[5]==max(r[5] for r in odd)==7
ordered = sorted(records, key=lambda r: r[2], reverse=True)
assert ordered[0] == top and ordered[1][0] == 'R6_8_1660'
assert max(r[3] for r in ordered[1:]) < top[2]
first=next(r for r in records if r[0]=='R6_4_155')
assert first[4].as_expr()==x*x-144*x+576
assert sum(1 for r in records if r[3]<first[2])==52
assert all(r[0]==first[0] or r[3]<first[2] or r[2]>first[3] for r in records)
initial=[r for r in records if r[3]<first[2]]
top_initial=max(initial,key=lambda r:r[2])
assert top_initial[0]=='R6_2_143' and top_initial[4].as_expr()==x*x-145*x+725
assert all(r==top_initial or r[3]<top_initial[2] for r in initial)
assert max(r[5] for r in initial)==7
assert [r[0] for r in initial if r[5]==7]==['R6_7_572']
print("Eleven odd-norm tables; Extended Haagerup attains both sharp bounds. Exactly 52 rank-six tables before R'(4).")

sectors = json.loads((root/"classified_rank6_tables.json").read_text())["rings"]
discriminants = set()
for row in sectors:
    matrices = [sp.Matrix(n) for n in row["N"]]
    casimir = sum((n*n.T for n in matrices), sp.zeros(6))
    factors = casimir.charpoly(x).as_poly().factor_list()[1]
    real_roots = [(interval, f) for f, _ in factors
                  for interval, _ in f.intervals(eps=sp.Rational(1, 10**7))]
    _, largest = max(real_roots, key=lambda pair: pair[0][0])
    if largest.degree() == 2:
        squarefree = sp.prod(p for p, e in sp.factorint(largest.discriminant()).items() if e%2)
        discriminants.add(squarefree if squarefree%4 == 1 else 4*squarefree)
assert discriminants and max(discriminants) <= 221
print("Quadratic field discriminants in the 32 classified tensors:", sorted(discriminants))
