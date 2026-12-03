"""Reconstruct the two based rings at quartic trace 1400; verify the rotation contradiction."""

from collections import defaultdict
from itertools import combinations_with_replacement, product
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "classification"))
from verify_quadratic_lowmass import groups


# Coordinates in (1, sqrt(5), sqrt(7), sqrt(35)). Dimension rows encode 2*x.
GLOBAL_DIMENSION = (350, 154, 130, 58)
VACUUM = (35, -7, -5, -1)  # 280 / GLOBAL_DIMENSION
UNIT = (2, 0, 0, 0)
ZERO = (0, 0, 0, 0)
GALOIS = ((-1, 1), (1, -1), (-1, -1))


def multiply(x, y):
    a, b, c, d = x
    e, f, g, h = y
    return (
        a*e + 5*b*f + 7*c*g + 35*d*h,
        a*f + b*e + 7*(c*h + d*g),
        a*g + c*e + 5*(b*h + d*f),
        a*h + d*e + b*g + c*f,
    )


def constant_term(x, y):
    return sum(s*a*b for s, a, b in zip((1, 5, 7, 35), x, y))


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
    return sign(a)*sign(a*a - 5*b*b)


def quartic_sign(x):
    a, b, c, d = x
    left, right = quadratic_sign(a, b), quadratic_sign(c, d)
    if left*right >= 0:
        return left or right
    return left*quadratic_sign(a*a + 5*b*b - 7*c*c - 35*d*d, 2*a*b - 14*c*d)


def candidate_dimensions():
    candidates = []
    for a, b, c, d in product(range(-18, 19), range(-8, 9),
                              range(-7, 8), range(-3, 4)):
        x = a, b, c, d
        if (a-b)%2 or (c-d)%2 or quartic_sign(subtract(x, UNIT)) < 0:
            continue
        # 280*Tr(x^2/D), where the mathematical x is half our stored tuple.
        diagonal = constant_term(VACUUM, multiply(x, x))
        if diagonal not in (70, 140, 210, 280):
            continue
        if any(quartic_sign(subtract(x, conjugate(x, g))) < 0 for g in GALOIS):
            continue
        # 140 times each coefficient of the difference between vacuum restrictions.
        gaps = [constant_term(x, subtract(conjugate(VACUUM, g), VACUUM))
                for g in GALOIS]
        if all(z >= 0 and z % 140 == 0 for z in gaps):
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
                # Both summands use a common denominator 560.
                quartic = constant_term(VACUUM, multiply(multiply(row[i], row[j]), row[k]))
                quadratic = (a[i]*a[j]*a[k] + delta*b[i]*b[j]*a[k]
                             + abs(delta)*(b[i]*a[j] + a[i]*b[j])*b[k])
                coefficient, remainder = divmod(quartic + 35*quadratic, 560)
                if remainder or coefficient < 0:
                    break
                tensor.append(coefficient)
            if len(tensor) == 216:
                completions.append((delta, tensor))
    return completions



def check():
    candidates = candidate_dimensions()
    bases = dimension_bases(candidates)
    tensors = reconstruct(bases)
    assert multiply(VACUUM, GLOBAL_DIMENSION) == (280,0,0,0)
    assert len(candidates) == 6
    assert bases == [(UNIT,UNIT,(7,3,3,1),(7,3,3,1),(10,4,4,2),(12,6,4,2))]
    assert sorted((d,max(t)) for d,t in tensors) == [(-4,10),(1,10)]
    for _,tensor in tensors:
        assert tensor[36*1+6*4:36*1+6*4+6] == [0,0,0,0,1,0]
        assert tensor[36*4+6*4] == 1 and tensor[36*4+6*4+4] == 6
    y = bases[0][4]
    numerator = constant_term(y, subtract(conjugate(VACUUM,(-1,1)), VACUUM))
    assert numerator == 140*3
    print("Trace 1400 has two tables, both with Y fixed, cubic multiplicity 6 and third indicator 3.")

    from verify_quartic_600_pairs import gram_frame, gram_entries, test_frame
    import verify_quartic_600 as s
    from fractions import Fraction
    alpha, pol = (420,5100,18000), (840,20400,144000,288000)
    group = s.groups[1]
    flips = (True,False,True)
    dims = [s.times(r,s.val(Fraction(2))) for r in s.root_interval(alpha)]
    rec = [s.recip(r) for r in dims]
    gram = gram_entries(dims,rec,group,flips)
    frames = gram_frame(gram,flips)
    assert gram == [[69,32,17],[32,16,8],[17,8,5]] and len(frames) == 4
    assert all(test_frame(pol,group,rec,flips,f)=='nonintegral' for f in frames)
    print("All four trace-840 frames have nonintegral structure constants.")


if __name__ == '__main__':
    check()
