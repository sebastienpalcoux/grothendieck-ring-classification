"""Reconstruct the odd-exponent ring with the extended Haagerup codegrees."""
from itertools import combinations_with_replacement, permutations, product
from math import isqrt
from pathlib import Path
import json
import sympy as sp


x = sp.Symbol("x")
modulus = sp.Poly(x**3 - 585*x**2 + 8450*x - 21125, x, domain=sp.QQ)


def elt(expression):
    return sp.Poly(expression, x, domain=sp.QQ) % modulus


def trace(value):
    value %= modulus
    return 3*value.nth(0) + 585*value.nth(1) + (585**2-2*8450)*value.nth(2)


def sign(value):
    """Use exact Sturm isolation at the largest root of the cubic."""
    value %= modulus
    if value.is_zero:
        return 0
    lo, hi = modulus.intervals()[-1][0]
    while value.count_roots(lo, hi):
        lo, hi = modulus.refine_root(lo, hi, eps=(hi-lo)/2)
    return sp.sign(value.eval((lo+hi)/2))


D = elt(x)
p = D.invert(modulus)
one = elt(1)
basis = [one, elt((x+5)/25), elt((x*x+260*x+650)/8125)]
for vector in basis:
    # Characteristic polynomial of multiplication, computed by traces.
    t, t2, t3 = [trace(vector**j) for j in range(1,4)]
    assert all(v.q == 1 for v in (t, (t*t-t2)/2, (t**3-3*t*t2+2*t3)/6))
assert sp.det(sp.Matrix([[trace(i*j) for i in basis] for j in basis])) == 169
G = sp.Matrix([[trace(i*j*p) for i in basis] for j in basis])
inverse = G.inv()
assert inverse == sp.Matrix([[30,-90,35],[-90,295,-115],[35,-115,45]])
s = elt(3*x*x/25 - 349*x/5 + 793)
other = elt(585) - D - s
for conjugate in (s,other):
    assert modulus.compose(conjugate) % modulus == elt(0)
def second(conjugate):
    return trace(D*conjugate.invert(modulus)**2)
assert second(s) == sp.Rational(27,5) and second(other) + sp.Rational(3,5) not in (2,4,6)
q = s.invert(modulus)-p
assert [trace(q*b) for b in basis] == [0,2,5]

bounds = [isqrt(int(inverse[i,i])) for i in range(3)]
cols = []
for coords in product(*(range(-b,b+1) for b in bounds)):
    w = sp.Matrix(coords)
    if 2*w[1]+5*w[2] != 1 or (w.T*G*w)[0] > 1:
        continue
    y = sum((c*b for c,b in zip(coords,basis)), elt(0))
    if sign(y-one) <= 0:
        continue
    if any(sign(y*y-(y.compose(t)%modulus)**2)<0 for t in (s,other)):
        continue
    cols.append((w,y))
assert len(cols) == 13
matrices = [w*w.T for w,y in cols]
vectors = []
for indices in combinations_with_replacement(range(len(cols)),5):
    total = sum((matrices[i] for i in indices),sp.diag(1,0,0))
    if total == inverse:
        vectors.append([one] + [cols[i][1] for i in indices])
assert len(vectors) == 2

def possible_triples(a,b,c):
    middle = trace(a*b*c*p)
    radius_sq = 5*(1-trace(a*a*p))*(1-trace(b*b*p))*(1-trace(c*c*p))
    assert radius_sq >= 0
    upper = int(sp.ceiling(abs(middle))) + isqrt(int(radius_sq))+1
    return [n for n in range(upper+1) if (n-middle)**2 <= radius_sq]

realizations = []
for dims in vectors:
    permitted = {}
    for i,j,k in combinations_with_replacement(range(1,6),3):
        permitted[(i,j,k)] = possible_triples(dims[i],dims[j],dims[k])
    assert max((n for v in permitted.values() for n in v),default=0) <= 7
    rows = {}
    for i,j in combinations_with_replacement(range(1,6),2):
        allowed = [permitted[tuple(sorted((i,j,k)))] for k in range(1,6)]
        rows[i,j] = []
        for counts in product(*allowed):
            value = sum((n*d for n,d in zip(counts,dims[1:])),elt(int(i==j)))
            if value == dims[i]*dims[j] % modulus:
                rows[i,j].append([int(i==j), *counts])
    if any(not v for v in rows.values()):
        assert len(rows[1,1]) == 0
        continue
    assert all(len(v)==1 for v in rows.values())
    def coefficient(i,j,k):
        if i==0:
            return int(j==k)
        if j==0:
            return int(i==k)
        return rows[tuple(sorted((i,j)))][0][k]
    realizations.append([[[coefficient(i,j,k) for k in range(6)] for j in range(6)] for i in range(6)])
assert len(realizations)==1
root = Path(__file__).resolve().parents[1]
data = json.loads((root/"rank6_atlas_crosswalk.json").read_text())
actual = next(v["N"] for v in data["modeled"] if v["id"]=="R6_7_2274")
result = realizations[0]
def matches(perm):
    return all(result[i][j][k]==actual[perm[i]][perm[j]][perm[k]]
               for i,j,k in product(range(6), repeat=3))
assert any(matches((0, *perm)) for perm in permutations(range(1,6)))
print("13 dimension columns, 2 multisets, 1 ring, the Extended Haagerup R6_7_2274.")
