"""Check the three-strand channels for the dimension 20+9√5 simple of B18-02829."""
from collections import Counter
from functools import lru_cache
from itertools import combinations
from math import prod
from pathlib import Path
from runpy import run_path
from sympy import Matrix, Poly, QQ, Rational, Symbol

path = Path(__file__).resolve()
source = next(folder / "verify_near40.py" for folder in (path.parent, path.parent.parent)
              if (folder / "verify_near40.py").is_file())
data = run_path(str(source))
fusion, twist, S = (data[key] for key in ("fusion", "twist", "S"))
field = QQ.cyclotomic_field(30)
roots = [field.unit**i for i in range(30)]
sqrt5 = roots[6] + roots[24] - roots[12] - roots[18]
d = 20 + 9*sqrt5
U = 4
den = data["DEN"]
def entry(i, j):
    a, b = S[i][j]
    return (a + b*sqrt5)/field(den)

# Entries of each spectrum are exponents of a fixed primitive thirtieth root.
a,b,c,e = -3,3,-10,10
all_exponents = (a,b,c,e,15)
full = (a,b,c,e)
channels = {
    0: [],
    1: [(8, full), (4, (c,)), (4, (e,))],
    2: [(8, (a,c,e)), (4, (b,c)), (4, (b,e))],
    3: [(8, (b,c,e)), (4, (a,c)), (4, (a,e))],
    4: [(1, all_exponents), (5, (c,)), (5, (e,))],
    5: [(8, full), (1, (a,b)), (10, (c,e))],
    **dict.fromkeys(range(6,12), [(2, (a,b,c))]),
    **dict.fromkeys(range(12,18), [(2, (a,b,e))]),
}
channel_exponent = {0:15, 2:a, 3:b, **dict.fromkeys(range(6,12),c), **dict.fromkeys(range(12,18),e)}
for y, blocks in channels.items():
    spectrum = Counter()
    for j, exponent in channel_exponent.items():
        spectrum[exponent] += fusion[U][j][y]
    model = Counter()
    for count, spectrum_block in blocks:
        model.update({v: count for v in spectrum_block})
    assert model == +spectrum

rot = sum(entry(5,i)*entry(0,j)*roots[(3*(twist[i]-twist[j]))%30]*fusion[i][j][U]
          for i in range(18) for j in range(18))
assert rot == field(3)

@lru_cache(None)
def overlaps(exponents, gamma2):
    """Tuba--Wenzl normalized spectral trace, Proposition 2.8(d)."""
    n = len(exponents)
    spec = [roots[i%30] for i in exponents]
    result = {(r,s):field.zero for r in all_exponents for s in all_exponents}
    for i,j in combinations(range(n),2):
        u,v = spec[i],spec[j]
        other = [t for k,t in enumerate(spec) if k not in (i,j)]
        if n == 2:
            num = -u*u + u*v - v*v
        elif n == 3:
            w, = other
            num = (u*u+v*w)*(v*v+u*w)
        elif n == 4:
            w,x = other
            num = -(u*u+gamma2)*(v*v+gamma2)*(gamma2+u*w+v*x)*(gamma2+u*x+v*w)/field(gamma2)
        else:
            num = (1-u+u*u)*(1-v+v*v)*prod((1+u*t)*(1+v*t) for t in other)
        denom = prod(u-t for k,t in enumerate(spec) if k!=i) * prod(v-t for k,t in enumerate(spec) if k!=j)
        r,s = exponents[i],exponents[j]
        result[r,s] = result[s,r] = num/denom
        assert num
    for r in exponents:
        result[r,r] = 1-sum(result[r,s] for s in exponents if s!=r)
    return result

dimension = [entry(0,i)/entry(0,0) for i in range(18)]
pair_dim = {s:sum(dimension[j] for j,v in channel_exponent.items() if v==s) for s in all_exponents}
for i in all_exponents:
    for j in all_exponents:
        total = sum(dimension[y]*multiplicity*overlaps(labels, -1 if y==1 else 1)[i,j]
                    for y,blocks in channels.items() for multiplicity,labels in blocks)
        assert total == pair_dim[i]*pair_dim[j]/d
diagonal = overlaps(full, 1)[a,a]
assert diagonal == (field(65)-29*sqrt5)/field(10)
# Use the power basis of the maximal real subfield, with t = 2 cos(pi/15).
x = Symbol("x")
real_polynomial = Poly(x**4+x**3-4*x**2-4*x+1,x)
interval = (Rational(195629520,10**8), Rational(195629521,10**8))
assert real_polynomial.count_roots(*interval) == 1
assert real_polynomial.count_roots(interval[1], 2) == 0
t = roots[1]+roots[-1]
def coordinates(value):
    vector = list(reversed(value.to_list()))
    return vector+[0]*(8-len(vector))
basis = Matrix([coordinates(t**j) for j in range(4)]).T
rows = list(basis.T.rref()[1])
convert = basis[rows,:].inv()
@lru_cache(None)
def positive(value):
    vector = Matrix(coordinates(value))
    coeffs = convert*vector[rows,:]
    assert basis*coeffs == vector
    # t > 0: select the lower endpoint for each signed monomial separately.
    return sum(c*interval[1 if c<0 else 0]**j for j,c in enumerate(coeffs)) > 0
for y,blocks in channels.items():
    for _,labels in blocks:
        entries = overlaps(labels,-1 if y==1 else 1)
        for i in labels:
            for j in labels:
                value = entries[i,j]
                assert positive(field(value) if isinstance(value,int) else value)
vector_spectrum = {(s+15)%30 for s in all_exponents}
exterior_spectrum = Counter((i+j)%30 for i,j in combinations(full,2))
exterior_spectrum[0] -= 1
assert vector_spectrum == {0,12,18,5,25}
assert +exterior_spectrum == Counter({0:1,7:1,23:1,13:1,17:1})
print("Verified all 18 three-strand decompositions, positive invariant forms, the cubic rotation trace 3, and all 25 adjacent-projector trace identities.")
