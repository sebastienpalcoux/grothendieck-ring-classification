"""Identify every modeled self-dual ring with global dimension of degree at most two."""
from collections import defaultdict
import json
from pathlib import Path
import sympy as sp

records = json.loads((Path(__file__).resolve().parents[1] / 'rank6_atlas_crosswalk.json').read_text())
x = sp.Symbol('x')
by_degree = defaultdict(list)
quadratic = []
for row in records['modeled']:
    if row['dual'] != list(range(6)):
        continue
    matrices = [sp.Matrix(tensor) for tensor in row['N']]
    casimir = sum((matrix * matrix.T for matrix in matrices), sp.zeros(6))
    polynomial = casimir.charpoly(x).as_poly()
    intervals = []
    for factor, _ in polynomial.factor_list()[1]:
        for (lower, upper), _ in factor.intervals(eps=sp.Rational(1, 10**5)):
            intervals.append((lower, upper, factor))
    intervals.sort(key=lambda item: item[0]); lower, upper, factor = intervals[-1]
    assert all(item[1] < lower for item in intervals[:-1])
    by_degree[factor.degree()].append(row['id'])
    if factor.degree() == 2:
        quadratic.append((lower, upper, row['id'], row['maximum_multiplicity'], factor))
expected = {1: (24, 36, 37), 2: (53, 75, 94, 97, 98, 128, 143, 144), 3: (218,), 4: (249,), 6: (345, 1712, 1764)}
assert len(by_degree[1]) == 10
assert set(by_degree[2]) == {f'R6_{mu}_{index}' for mu, indices in expected.items() for index in indices}
assert 'R6_2_94' in by_degree[2]
lower, upper, name, mu, factor = max(quadratic, key=lambda item: item[0])
assert all(item[1] < lower for item in quadratic if item[2] != name)
assert (name, mu) == ('R6_6_1764', 6) and mu == max(item[3] for item in quadratic)
assert factor.as_expr().expand() == ((x-136)**2-32**2*17).expand()
print('10 rational and 16 quadratic self-dual rings; quadratic maxima attained by R6_6_1764.')
