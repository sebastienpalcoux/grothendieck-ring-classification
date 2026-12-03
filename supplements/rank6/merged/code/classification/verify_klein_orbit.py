"""Verify eight fermionic quotient characters over the 24th cyclotomic field."""
from fractions import Fraction
import json
from pathlib import Path

from sympy import QQ

field = QQ.cyclotomic_field(24)
z = field.unit
one = field.one
zero = field.zero
sqrt2 = z**3 + z**-3
imaginary = z**6
assert sqrt2**2 == 2*one and imaginary**2 == -one

data = json.loads(Path(__file__).with_name("klein_orbit_columns.json").read_text())
reps = data["representatives"]
pairs = [(i, data["fermion_partners"][i]) for i in reps]
assert pairs == [(0,1),(2,3),(5,6),(8,9),(10,11),(16,18),(17,19),(22,23)]
assert sorted(i for pair in pairs for i in pair) == data["centralizing_labels"]
assert data["duals"][5:7] == [17,16]
assert reps[5:7] == [16,17]

def element(coefficients, root):
    value = zero
    for coefficient in coefficients:
        r = Fraction(coefficient)
        value = value*root + field.convert(QQ(r.numerator, r.denominator))
    return value

def perron(d):
    return [one,d,d,2*d,2*d,one+2*d,one+2*d,one+4*d]

def codegree_36(i):
    return [n*one for n in (1,-2,-2,2,2)] + [-3*i,3*i,-one]

characters = []
degrees = []
for vacuum, column in zip(data["vacuum_entries"], data["columns"]):
    row = [element(v,z)/element(vacuum,z) for v in column]
    conjugate = [element(v,z**-1)/element(vacuum,z**-1) for v in column]
    characters.append(row)
    degrees.append(sum((a*b for a,b in zip(row,conjugate)),zero))
assert characters[0] == perron(4*one+3*sqrt2)
assert characters[7] == perron(4*one-3*sqrt2)
assert characters[1:3] in ([codegree_36(imaginary),codegree_36(-imaginary)],
                           [codegree_36(-imaginary),codegree_36(imaginary)])
assert all(row[5:7] == [zero,zero] for row in characters[3:5])
assert all(row[3:5] == [zero,zero] for row in characters[5:7])
assert degrees == [1224*one+864*sqrt2] + [v*one for v in (36,36,9,9,8,8)] + [1224*one-864*sqrt2]
assert 9*8*(one/degrees[-1]-one/degrees[0])**2 == 16*one
print("Eight quotient character columns verified over Q(zeta_24); the projection test gives 16/9.")
