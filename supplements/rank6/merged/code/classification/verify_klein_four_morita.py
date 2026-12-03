"""Replay the R'(4) Morita and rank-sixteen condensation calculations.

Pass Palcoux's public r155_modular/reconstruction.json as the optional first
argument to compare all 4096 fusion coefficients with the rank-26 certificate.
The companion table retains the Anyon Atlas integer lift, twists and algebra
of F16-00405 from data/records/fusion/F16-00405.json and
data/records/by-id/F16-00405.json at anyonatlas.org.
"""
import json
import sys
from fractions import Fraction
from itertools import combinations_with_replacement
from pathlib import Path

data = json.loads(Path(__file__).with_name('F16_00405_certificate.json').read_text())
assert data['id'] == 'F16-00405' and len(data['lifts']) == 1
atlas_labels = [1,0,2,5,3,6,8,10,9,11,17,16,19,18,23,22]
even = set(atlas_labels)
frozen_twists = [12,0,0,12,21,0,12,21,4,16,8,20,5,5,13,13,6,6,18,18,9,9,12,0,18,0]
assert [Fraction(frozen_twists[j],24) for j in atlas_labels] == list(map(Fraction,data['twistPhaseFractions']))
cond = data['condensation']
assert [atlas_labels[i] for i,x in enumerate(cond['multiplicities']) if x] == [1,23]
assert sum(cond['multiplicities']) == 2 and not cond['flags']['guaranteed']
assert cond['condensateIds'] == ['F04-00005']
N = {i:{j:{k:0 for k in even} for j in even} for i in even}
lift = data['lifts'][0]
for pos,(i,j) in enumerate(combinations_with_replacement(atlas_labels,2)):
    left,right = lift['offsets'][pos:pos+2]
    for k,n in zip(lift['terms'][left:right:2],lift['terms'][left+1:right:2]):
        N[i][j][atlas_labels[k]] = N[j][i][atlas_labels[k]] = n

# Positive dimensions in the basis 1,d with d^2=2+8d.
dimensions = dict(zip(atlas_labels,[(1,0)]*2+[(0,1)]*4+[(0,2)]*4+[(1,2)]*4+[(1,4)]*2))
def mul(q,r):
    a,b=q
    c,d=r
    return a*c+2*b*d, a*d+b*c+8*b*d
for i in even:
    for j in even:
        assert mul(dimensions[i],dimensions[j]) == tuple(
            sum(N[i][j][k]*dimensions[k][m] for k in even) for m in [0,1])
assert tuple(sum(mul(q,q)[i] for q in dimensions.values()) for i in [0,1]) == mul((72,0),(2,8))

labels = [1,0,2,5,16,18]
def gram(i,j):
    return int(i==j)+N[23][i][j]
assert [[gram(i,j) for j in labels] for i in labels] == [
    [1,0,0,0,0,0], [0,1,0,0,0,0], [0,0,1,0,1,1],
    [0,0,0,1,1,1], [0,0,1,1,3,2], [0,0,1,1,2,3]]
assert all(gram(16,j)==gram(17,j) and gram(18,j)==gram(19,j) for j in even)
# Check every entry of the full six-row branching Gram, independently of dimension counts.
branch = {}
for j in even:
    m = [gram(i,j) for i in labels]
    m[4] -= m[2]+m[3]
    m[5] -= m[2]+m[3]
    assert min(m)>=0
    branch[j]=m
for i in even:
    for j in even:
        assert gram(i,j)==sum(a*b for a,b in zip(branch[i],branch[j]))
# Multiplicity of the internal end on the two orbits and cross multiplicities.
allowed = [(a,c,p,q) for a in range(5) for c in range(3) for p in range(5) for q in range(p+1)
           if a+2*c==4 and (p+q)**2==1+4*a*c and p-q==1]
assert allowed==[(0,2,1,0),(2,1,2,1),(4,0,1,0)]

# Fermion S-row on [unit,23,25,18,19,24] as cyclotomic polynomials.
A,B,C,D = ['-1/8','0','1/8','0','1/8','-1/6'], ['-1/8','0','1/8','0','1/8','1/6'], ['1/4','0','-1/4','0','-1/4','0'], ['-1/8','0','1/8','0','1/8','0']
frow = [A,B,C,D,D,C]
# In Q[z]/Phi_24, sqrt(2)=z^3+z^-3=-z^5+z^3+z, with z=e^{2 pi i/24}.
sqrt_two = [-1,0,1,0,1,0]
for t in range(3):
    coeff=[sum(w*Fraction(r[j]) for w,r in zip([1,1,1,t,t,2-t],frow)) for j in range(6)]
    assert coeff==[Fraction(t-1,2)*a for a in sqrt_two]
if len(sys.argv)>1:
    raw=json.loads(Path(sys.argv[1]).read_text())
    assert all(raw['fusion_rules'][i][j][k]==N[i][j][k] for i in even for j in even for k in even)
    assert all(not raw['fusion_rules'][i][j][k] for i in even for j in even for k in set(range(26))-even)
    assert [raw['normalized_S'][0][j] for j in [1,23,25,18,19,24]]==frow
print('Verified rank-16 fusion, twists, condensation Gram, Lagrangian row and three module actions.')
