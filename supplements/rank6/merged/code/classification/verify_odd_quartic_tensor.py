"""Recover the simple dimensions at the odd quartic spectrum and bound the tensor."""
from functools import lru_cache
from itertools import combinations_with_replacement, product
from math import isqrt, lcm

import sympy as sp


x = sp.Symbol("x")
modulus = sp.Poly(x**4 - x**3 - 4*x**2 + 4*x + 1, x, domain=sp.QQ)


def element(expression):
    return sp.Poly(expression, x, domain=sp.QQ) % modulus


def trace(value):
    # Newton sums of the power basis of the maximal real field at 15.
    coefficients = reversed((value % modulus).all_coeffs())
    return sum(power_trace * coefficient
               for power_trace, coefficient in zip((4, 1, 9, 1), coefficients))


@lru_cache(None)
def perron_sign(value):
    value %= modulus
    if value.is_zero:
        return 0
    lo, hi = modulus.intervals()[-1][0]
    while value.count_roots(lo, hi):
        lo, hi = modulus.refine_root(lo, hi, eps=(hi-lo)/2)
    return sp.sign(value.eval((lo+hi)/2))


basis = [element(x**i) for i in range(4)]
frobenius = element(x**2-2)
square = frobenius.compose(frobenius) % modulus
inverse = square.compose(frobenius) % modulus
assert frobenius.compose(inverse) % modulus == element(x)
conjugations = [frobenius, square, inverse]

dimension = element(90*x**3 + 75*x**2 - 225*x - 45)
assert dimension**4 % modulus == element(360*dimension**3 - 5850*dimension**2
                                        + 30375*dimension - 50625)
assert all(perron_sign(dimension - dimension.compose(g)) > 0 for g in conjugations)
weight = dimension.invert(modulus)
inverse_weight = weight.compose(inverse) % modulus
assert trace(dimension * inverse_weight**2) + sp.Rational(2, 5) == 6

gram = sp.Matrix([[trace(a*b*weight) for b in basis] for a in basis])
inverse_gram = gram.inv()
bounds = [isqrt(int(inverse_gram[i, i])) for i in range(4)]
indicator = [trace((inverse_weight-weight)*a) for a in basis]
assert bounds == [3, 12, 4, 5]
assert indicator == [0, -sp.Rational(1, 3), sp.Rational(1, 3), -sp.Rational(2, 3)]
denominator = lcm(*(entry.q for entry in gram))
integer_gram = [[int(gram[i, j]*denominator) for j in range(4)] for i in range(4)]

columns = []
for coordinates in product(*(range(-bound, bound+1) for bound in bounds)):
    if sum(c*t for c, t in zip(coordinates, indicator)) != 1:
        continue
    norm = sum(coordinates[i]*coordinates[j]*integer_gram[i][j]
               for i, j in product(range(4), repeat=2))
    if norm > denominator:
        continue
    value = sum((c*a for c, a in zip(coordinates, basis)), element(0))
    if perron_sign(value-element(1)) <= 0:
        continue
    if all(perron_sign(value**2 - value.compose(g)**2) >= 0 for g in conjugations):
        columns.append((coordinates, value))
assert len(columns) == 4

# Sum of six outer products; the tensor unit already supplies the (0,0) entry.
pairs = list(combinations_with_replacement(range(4), 2))
target = [inverse_gram[i, j] - int(i == j == 0) for i, j in pairs]
outer_products = [[v[i]*v[j] for i, j in pairs] for v, _ in columns]
multisets = []
for indices in combinations_with_replacement(range(len(columns)), 5):
    if all(sum(outer_products[k][j] for k in indices) == target[j] for j in range(len(pairs))):
        multisets.append(indices)
assert multisets == [(0, 0, 1, 2, 3)]

# Character inversion bounds the two residual coordinates by Cauchy–Schwarz.
values = [columns[k][1] for k in multisets[0]]
maximum = 1
for a, b, c in combinations_with_replacement(values, 3):
    center = trace(a*b*c*weight)
    error_squared = 15 * (1-trace(a*a*weight)) * (1-trace(b*b*weight)) * (1-trace(c*c*weight))
    assert error_squared >= 0
    limit = int(sp.ceiling(abs(center))) + isqrt(int(error_squared)) + 1
    allowed = [n for n in range(limit+1) if (n-center)**2 <= error_squared]
    assert allowed
    maximum = max(maximum, max(allowed))
assert maximum == 4
print("The four columns are", [v for v, _ in columns])
print("The unique five-column multiset is", multisets[0])
print("Every fusion coefficient is at most", maximum)
