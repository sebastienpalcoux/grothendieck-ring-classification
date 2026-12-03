"""Classify codegree three on the modeled atlas and verify the integer row inequalities."""
import json
from itertools import product
from pathlib import Path

from sympy import Matrix, eye, zeros

base = Path(__file__).resolve().parent.parent
atlas = next(p for p in (base / "rank6_atlas_crosswalk.json",base / "round6_release/rank6_atlas_crosswalk.json") if p.is_file())
rows = json.loads(atlas.read_text())
found = []
for r in rows["modeled"] + rows["unresolved"]:
    matrices = [Matrix(n) for n in r["N"]]
    gram = sum((m*m.T for m in matrices), zeros(6))
    if r["commutative"]:
        has_three = (gram-3*eye(6)).det()==0
    else:
        # Two scalar lines and one 2 x 2 block. The latter has eigenvalue 2f,
        # with multiplicity 4. The two scalar lines together have dimension 2.
        at_three = 6-(gram-3*eye(6)).rank()
        at_six = 6-(gram-6*eye(6)).rank()
        has_three = at_three%4 != 0 or at_six >= 4
    if has_three:
        found.append(r["id"])
assert set(found)=={"R6_1_14","R6_1_15","R6_2_144","R6_3_47","R6_3_141"}
for k, expected in ((3,[(0,0,0),(1,-1,0)]),(4,[])):
    candidates = []
    for row in product(range(-3,4), repeat=6-k):
        a,*tail = row
        h = k+sum(x*x for x in row)
        if tail==sorted(tail) and sum(row)==3-k and h<=9 and 3*a>=2*h-9:
            candidates.append(row)
    assert candidates==expected
for c in (4,5):
    e = c-6
    assert c*e < 2*(12+e*e)-c*c
print("Codegree-three rings:", ", ".join(found))
