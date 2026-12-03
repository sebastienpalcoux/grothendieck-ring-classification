"""Reconstruct all four based rings at the quartic dimension of trace 576."""

from collections import defaultdict
from itertools import combinations_with_replacement, product
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "classification"))
from verify_quadratic_lowmass import groups


# Coordinates in (1, sqrt(2), sqrt(3), sqrt(6)). Dimension rows encode 2*x.
GLOBAL_DIMENSION = (144, 96, 80, 56)
VACUUM = (6, 0, -2, -1)  # 48 / GLOBAL_DIMENSION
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
    for a, b, c, d in product(range(-12, 13, 2), range(-8, 9),
                              range(-6, 7, 2), range(-4, 5)):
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


def check_presentation(delta, tensor):
    if max(tensor) == 8:
        order = (0, 2, 1, 3, 4, 5)
        extension = (3, 3, 4)
        rho_multiplicity = 0
    else:
        order = (0, 1, 2, 3, 4, 5)
        extension = (1, 1, 2)
        rho_multiplicity = 2
    base = (
        ((1, 0, 0), (0, 1, 0), (0, 0, 1)),
        ((0, 1, 0), (1, 0, 0), (0, 0, 1)),
        ((0, 0, 1), (0, 0, 1), (1, 1, rho_multiplicity)),
    )
    constant = int(delta < 0)  # index of 1 or of g
    for i, j, k in product(range(6), repeat=3):
        a, b, c = i % 3, j % 3, k % 3
        degree = i // 3 + j // 3
        if degree < 2:
            expected = base[a][b][c] if degree == k // 3 else 0
        elif k < 3:
            expected = sum(base[a][b][t]*base[constant][t][c] for t in range(3))
        else:
            expected = sum(base[a][b][t]*extension[u]*base[t][u][c]
                           for t, u in product(range(3), repeat=2))
        assert tensor[36*order[i] + 6*order[j] + order[k]] == expected


def check():
    candidates = candidate_dimensions()
    bases = dimension_bases(candidates)
    completions = reconstruct(bases)
    assert (len(candidates), len(bases)) == (16, 3)
    assert sorted((d, max(n)) for d, n in completions) == [(-4, 8), (-4, 16), (1, 8), (1, 16)]
    for delta, tensor in completions:
        check_presentation(delta, tensor)
    print("16 dimensions, 3 dimension bases, 4 complete tensors checked.")

    half_e6 = (UNIT, UNIT, (2, 0, 2, 0), (4, 2, 2, 2), (4, 2, 2, 2), (10, 8, 6, 4))
    vacuum_coeffs = tuple(zip(*(multiply(VACUUM, z) for z in half_e6)))
    assert vacuum_coeffs == (
        (12, 12, 0, 0, 0, 0), (0, 0, -6, -6, -6, 6),
        (-4, -4, 8, 0, 0, 0), (-2, -2, -2, 4, 4, -2),
    )
    assert all(constant_term(half_e6[i], half_e6[j]) == 8
               for i, j in product((3, 4), (0, 1)))
    assert 16*3*12*VACUUM[2]**2 == 48**2 == 16*6*24*VACUUM[3]**2
    print("Both saturation norms and all four indicator Gram entries checked.")


if __name__ == "__main__":
    check()
