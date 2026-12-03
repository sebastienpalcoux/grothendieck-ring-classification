"""Count the quadratic sectors in the rank-six atlas and compare their Perron roots."""
import json
from pathlib import Path
import sympy as sp


def modeled_records():
    source = Path(__file__).resolve().parents[1] / 'rank6_atlas_crosswalk.json'
    x = sp.symbols('x')
    for row in json.loads(source.read_text())['modeled']:
        matrices = [sp.Matrix(m) for m in row['N']]
        casimir = sum((m*m.T for m in matrices), sp.zeros(6))
        factors = casimir.charpoly(x).as_poly().factor_list()[1]
        roots = [(interval, f) for f, _ in factors
                 for interval, _ in f.intervals(eps=sp.Rational(1,10**8))]
        (lo,hi), largest = max(roots, key=lambda item:item[0][0])
        if largest.degree() != 2:
            continue
        commutative = all(a*b==b*a for a in matrices for b in matrices)
        golden = sp.integer_nthroot(int(5*largest.discriminant()),2)[1]
        pairs = sum(count for f,count in factors if f.degree()==2)
        has_four = any(f.eval(8 if not commutative and count==4 else 4)==0
                       for f,count in factors)
        yield (row['id'],golden,pairs,has_four,row['maximum_multiplicity'],lo,hi)


records = list(modeled_records())
assert len(records)==25
single = [r for r in records if r[1] and r[2]==1]
assert {r[0] for r in single}=={'R6_2_34','R6_2_98','R6_5_17'}
assert max(r[4] for r in single)==5
assert all(r[6] < next(t[5] for t in single if t[0]=='R6_2_98')
           for r in single if r[0]!='R6_2_98')
without = [r for r in records if not r[3]]
assert {r[0] for r in without}=={'R6_1_11','R6_1_15','R6_1_36','R6_1_37','R6_2_128',
                                  'R6_2_143','R6_2_144','R6_3_218','R6_5_17','R6_6_1712'}
assert max(r[4] for r in without)==6
assert all(r[6] < next(t[5] for t in without if t[0]=='R6_2_143')
           for r in without if r[0]!='R6_2_143')
golden = [r for r in records if r[1]]
assert len(golden) == 9
top = next(r for r in golden if r[0] == 'R6_6_1712')
assert max(r[4] for r in golden) == top[4] == 6
assert all(r[6] < top[5] for r in golden if r != top)
assert top[5] < 70 + 30 * sp.sqrt(5) < top[6]
print('25 quadratic rings, including nine golden rings. The golden maximum is 70+30√5, with multiplicity six. Ten quadratic rings have no formal codegree four.')
