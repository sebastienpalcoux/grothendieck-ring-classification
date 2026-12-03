"""Reconstruct six based tensors at quartic trace 1920."""

from collections import defaultdict
from itertools import combinations_with_replacement, product
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "classification"))
from verify_quadratic_lowmass import groups


# Coordinates in (1, sqrt(2), sqrt(3), sqrt(6)). Dimension rows encode 2*x.
GLOBAL_DIMENSION = (480, 336, 272, 192)
VACUUM = (6, -3, -1, 0)  # 48 / GLOBAL_DIMENSION
UNIT = (2, 0, 0, 0)
ZERO = (0, 0, 0, 0)
GALOIS = ((-1, 1), (1, -1), (-1, -1))


def multiply(x, y):
    a, b, c, d = x
    e, f, g, h = y
    return (
        a*e + 2*b*f + 3*c*g + 6*d*h,
        a*f + b*e + 3*(c*h + d*g),
        a*g + c*e + 2*(b*h + d*f),
        a*h + d*e + b*g + c*f,
    )


def constant_term(x, y):
    return sum(s*a*b for s, a, b in zip((1, 2, 3, 6), x, y))


def conjugate(x, signs):
    s, t = signs
    a, b, c, d = x
    return a, s*b, t*c, s*t*d


def subtract(x, y):
    return tuple(a-b for a, b in zip(x, y))


def total(vectors):
    return tuple(map(sum, zip(*vectors)))


def sign(n):
    return (n > 0) - (n < 0)


def quadratic_sign(a, b):
    if sign(a)*sign(b) >= 0:
        return sign(a) or sign(b)
    return sign(a)*sign(a*a - 2*b*b)


def quartic_sign(x):
    a, b, c, d = x
    left, right = quadratic_sign(a, b), quadratic_sign(c, d)
    if left*right >= 0:
        return left or right
    return left*quadratic_sign(a*a + 2*b*b - 3*c*c - 6*d*d, 2*a*b - 6*c*d)


def candidate_dimensions():
    candidates = []
    for a, b, c, d in product(range(-20, 21, 2), range(-15, 16),
                              range(-12, 13, 2), range(-9, 10)):
        x = a, b, c, d
        if (b-d) % 2 or quartic_sign(subtract(x, UNIT)) < 0:
            continue
        # 48*Tr(x^2/D), where the mathematical x is half our stored tuple.
        diagonal = constant_term(VACUUM, multiply(x, x))
        if diagonal not in (12, 24, 36, 48):
            continue
        if any(quartic_sign(subtract(x, conjugate(x, g))) < 0 for g in GALOIS):
            continue
        # 24 times each coefficient of the difference between vacuum restrictions.
        gaps = [constant_term(x, subtract(conjugate(VACUUM, g), VACUUM))
                for g in GALOIS]
        if all(z >= 0 and z % 24 == 0 for z in gaps):
            candidates.append(x)
    return candidates


def dimension_bases(candidates):
    target = subtract(tuple(4*c for c in GLOBAL_DIMENSION), multiply(UNIT, UNIT))

    def sum_squares(xs):
        return total(multiply(x, x) for x in xs)

    pairs = defaultdict(list)
    for pair in combinations_with_replacement(candidates, 2):
        pairs[sum_squares(pair)].append(pair)
    bases = set()
    for triple in combinations_with_replacement(candidates, 3):
        for pair in pairs.get(subtract(target, sum_squares(triple)), ()):
            row = (UNIT,) + tuple(sorted(triple + pair))
            if all(total(multiply(x, conjugate(x, g)) for x in row) == ZERO
                   for g in GALOIS):
                bases.add(row)
    return sorted(bases)


def reconstruct(bases):
    completions = []
    for row in bases:
        for delta, a, b in groups(4, 2):
            if any(sum(coeff*x[h] for coeff, x in zip(r, row))
                   for r in (a, b) for h in range(4)):
                continue
            tensor = []
            for i, j, k in product(range(6), repeat=3):
                # Both summands use a common denominator 96.
                quartic = constant_term(VACUUM, multiply(multiply(row[i], row[j]), row[k]))
                quadratic = (a[i]*a[j]*a[k] + delta*b[i]*b[j]*a[k]
                             + abs(delta)*(b[i]*a[j] + a[i]*b[j])*b[k])
                coefficient, remainder = divmod(quartic + 6*quadratic, 96)
                if remainder or coefficient < 0:
                    break
                tensor.append(coefficient)
            if len(tensor) == 216:
                completions.append((delta, tensor))
    return completions



