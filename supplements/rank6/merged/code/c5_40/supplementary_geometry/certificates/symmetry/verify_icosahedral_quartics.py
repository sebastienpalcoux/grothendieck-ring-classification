"""Exact quartic invariant certificate for the binary icosahedral group.

Uses only the Python standard library.  The 120 unit quaternions of the
600-cell are generated explicitly, then closure is checked.  A coordinate
(a,b) denotes (a+b*sqrt(5))/4, so all group operations use integers.
The character of the defining SU(2) representation is twice the real
quaternion coordinate; its sqrt(5)-conjugate is the other faithful 2.
"""
from collections import Counter
from fractions import Fraction
from itertools import permutations, product
import json
from pathlib import Path


def parity(p):
    return sum(p[i] > p[j] for i in range(4) for j in range(i+1, 4)) % 2


group = set()
for i in range(4):
    for sign in (-1, 1):
        q = [(0, 0)] * 4
        q[i] = (4*sign, 0)
        group.add(tuple(q))
for signs in product((-1, 1), repeat=4):
    group.add(tuple((2*s, 0) for s in signs))
for signs in product((-1, 1), repeat=3):
    base = ((0, 0), (2*signs[0], 0),
            (signs[1], signs[1]), (-signs[2], signs[2]))
    for p in permutations(range(4)):
        if parity(p) == 0:
            group.add(tuple(base[i] for i in p))
assert len(group) == 120


def qmul(u, v):
    # Quaternion multiplication table in the order (1,i,j,k).
    target = ((0, 1, 2, 3), (1, 0, 3, 2),
              (2, 3, 0, 1), (3, 2, 1, 0))
    sign = ((1, 1, 1, 1), (1, -1, 1, -1),
            (1, -1, -1, 1), (1, 1, -1, -1))
    out = [[0, 0] for _ in range(4)]
    for i, (a, b) in enumerate(u):
        for j, (c, d) in enumerate(v):
            k, s = target[i][j], sign[i][j]
            out[k][0] += s*(a*c+5*b*d)
            out[k][1] += s*(a*d+b*c)
    assert all(a % 4 == b % 4 == 0 for a, b in out)
    return tuple((a//4, b//4) for a, b in out)


for u in group:
    for v in group:
        assert qmul(u, v) in group


def mul(x, y):
    a, b = x
    c, d = y
    return a*c+5*b*d, a*d+b*c


def power(x, n):
    out = (Fraction(1), Fraction(0))
    for _ in range(n):
        out = mul(out, x)
    return out


def polynomial(x, coeffs):
    out = [Fraction(0), Fraction(0)]
    for n, coefficient in enumerate(coeffs):
        term = power(x, n)
        for j in range(2):
            out[j] += coefficient*term[j]
    return tuple(out)


characters = Counter()
for q in group:
    a, b = q[0]
    chi = (Fraction(a, 2), Fraction(b, 2))
    conjugate = (chi[0], -chi[1])
    characters[chi, conjugate] += 1


def moment(a, b):
    out = [Fraction(0), Fraction(0)]
    for (chi, conjugate), count in characters.items():
        term = mul(power(chi, a), power(conjugate, b))
        for j in range(2):
            out[j] += count*term[j]
    assert out[1] == 0 and out[0] % 120 == 0
    return int(out[0]/120)


assert [moment(2, 0), moment(1, 1), moment(0, 2)] == [1, 0, 1]
quartics = [moment(a, 4-a) for a in range(5)]
assert quartics == [2, 0, 1, 0, 2]
low_degree=[]
su2_moments={0:1,1:0,2:1,3:0,4:2}
for a in range(5):
    for b in range(5-a):
        value=moment(a,b)
        expected=su2_moments[a]*su2_moments[b]
        assert value==expected
        low_degree.append([a,b,value])
# Nine actual characters: 1, V, V', Sym2(V), Sym2(V'), Sym3(V),
# V tensor V', Sym4(V), Sym5(V).  Orthogonality and the squared-degree
# sum certify that there are no other two-dimensional irreducibles.
rows=[]
for (chi, conjugate),count in characters.items():
    rows.append((count,[(Fraction(1),Fraction(0)),chi,conjugate,
                       polynomial(chi,[-1,0,1]),
                       polynomial(conjugate,[-1,0,1]),
                       polynomial(chi,[0,-2,0,1]),mul(chi,conjugate),
                       polynomial(chi,[1,0,-3,0,1]),
                       polynomial(chi,[0,3,0,-4,0,1])]))
for i in range(9):
    for j in range(9):
        total=[Fraction(0),Fraction(0)]
        for count, row in rows:
            value=mul(row[i],row[j])
            for k in range(2): total[k]+=count*value[k]
        assert total==[Fraction(120*int(i==j)),Fraction(0)]
degrees=[1,2,2,3,3,4,4,5,6]
assert sum(x*x for x in degrees)==120
result = {
    "group_order": 120,
    "exact_products_checked": 14400,
    "defining_characters_irreducible_and_inequivalent": True,
    "complete_irreducible_character_degrees": degrees,
    "complete_character_orthogonality_exact": True,
    "quartic_invariant_dimensions_a_equals_0_through_4": quartics,
    "mixed_invariant_dimensions_through_degree_four": low_degree,
    "continuous_Sp1_or_Sp1_times_Sp1_dimensions": [2, 0, 1, 0, 2],
    "scope": "Supports solvability of the tensor automorphism group in the balanced gauge; does not exclude all categorifications."
}
path = Path(__file__).with_suffix(".json")
path.write_text(json.dumps(result, indent=2) + "\n")
print(json.dumps(result, indent=2))
