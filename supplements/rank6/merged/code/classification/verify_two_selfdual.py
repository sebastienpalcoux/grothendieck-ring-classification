"""Check finite Gram forms, the original five census entries, and all six realized two-self-dual rings."""
from fractions import Fraction
from itertools import product
from math import gcd, isqrt
from pathlib import Path
import json

profiles = []
for f in range(5, 8):
    m = f - 4
    for B,C,E in product(range(1, isqrt(f*m)+1),repeat=3):
        n = B*B+2*C*C+2*E*E
        if C>E or gcd(B,gcd(C,E))!=1 or f*m % n:
            continue
        v=(0,B,C,C,E,E)
        for X,Y,Z in product(range(-isqrt(4*m),isqrt(4*m)+1),repeat=3):
            if X*X+2*Y*Y+2*Z*Z!=4*m or X*B+2*Y*C+2*Z*E:
                continue
            w=(m,X,Y,Y,Z,Z)
            if any((Fraction(i*j,m)+Fraction(f*l*k,n)).denominator!=1
                   for i,l in zip(w,v) for j,k in zip(w,v)):
                continue
            profiles.append((f,B,C,E,X,Y,Z))
assert profiles==[(5,1,1,1,0,-1,1),(5,1,1,1,0,1,-1)]
atlas=json.loads((Path(__file__).resolve().parents[1]/'rank6_atlas_crosswalk.json').read_text())
def selfdual_count(r):
    return sum(i==s for i,s in enumerate(r['dual']))
assert {r['id'] for r in atlas['modeled'] if selfdual_count(r)==2}=={
    'R6_1_1','R6_1_6','R6_1_7','R6_1_11','R6_5_17'}
assert all(selfdual_count(r)!=2 for r in atlas['unresolved'])
models=json.loads((Path(__file__).resolve().parents[1]/'rank6_models.json').read_text())['rings']
complete_two={r['atlas_id'] for r in models
              if sum(bool(r['N'][i][i][0]) for i in range(6))==2}
assert complete_two=={
    'R6_1_1','R6_1_6','R6_1_7','R6_1_11','R6_5_17','C5+40'}
assert max(r['maximum_multiplicity'] for r in models
           if r['atlas_id'] in complete_two)==40
print('Two oriented Gram forms, five original census entries, and six realized two-self-dual rings including C5+40.')
from sympy import Matrix, zeros, symbols
t=symbols('t')
fixed,cyclic={},set()
for r in atlas['modeled']+atlas['unresolved']:
    inv=r['invertible_basis']
    if len(inv)!=4:
        continue
    tensor=r['N']
    if any(not tensor[i][i][0] for i in inv):
        cyclic.add(r['id'])
    exterior=set(range(6))-set(inv)
    if all(tensor[i][j][j] for i in inv for j in exterior):
        matrices=list(map(Matrix,tensor))
        casimir=sum((m*m.T for m in matrices),zeros(6))
        fixed[r['id']]=(r['maximum_multiplicity'],casimir.charpoly(t).as_expr().factor())
assert cyclic==set('R6_1_1 R6_1_3 R6_1_4 R6_2_2 R6_2_4 R6_2_11'.split())
assert set(fixed)==set('R6_2_11 R6_2_36 R6_2_69 R6_2_71 R6_4_249 R6_7_572'.split())
assert fixed['R6_4_249'][1]==((t-4)**3*(t-12)*(t*t-96*t+576)).factor()
assert max(h for h,_ in fixed.values())==7
print('Six fixed-action rings and six rings with cyclic group of four invertibles.')
