"""Odd-norm cubic fields: bound the elementary symmetric functions.

No list of fields, units, fusion coefficients or realizations is input.
The polynomial tests allow extraneous shapes. They give upper bounds.
"""

from fractions import Fraction
from functools import lru_cache
from math import ceil, isqrt, prod

from integral import divisors, factors


def conductors(top):
    for c in range(7, top+1):
        if all((p % 3 == 1 and v == 1) or (p == 3 and v == 2)
               for p, v in factors(c)):
            yield c


def norms(c):
    return [C for C in divisors(c*c) if all(v <= 2 for p, v in factors(C))]


def ceiling_cube_root(n):
    x = 1
    while x**3 < n:
        x += 1
    return x


@lru_cache(None)
def shapes(C, W):
    # Return A, B, C, positive square root of the discriminant.
    out = []
    R = ceiling_cube_root(2*W*C)
    step = prod(p for p, v in factors(C))
    if C == 7:
        out.append((7, 14, 7, 7))
    for A in range(step, 4*W*R+1, step):
        if A**3 <= 27*C:
            continue
        for B in range(C, min(A*A//4, 2*A*R)+1, C):
            if B*B <= 3*A*C:
                continue
            d = B*B*(A*A-4*B) + (18*A*B-4*A**3-27*C)*C
            if d > 0 and isqrt(d)**2 == d:
                out.append((A, B, C, isqrt(d)))
    return out


def numerators(A, B, C, d):
    J = A*A*B-2*B*B-3*A*C
    return (J+A*d, J-A*d)


def single():
    results = set()
    for c in conductors(136):
        for n in norms(c):
            for A, B, C, d in shapes(n, 42):
                if d % c:
                    continue
                for twice in numerators(A, B, C, d):
                    for m in (1, 3, 5, 7):
                        L, rem = divmod(twice, 2*m*C)
                        if rem or L % 2 == 0 or L <= A or 6*L > 35*A:
                            continue
                        if L**3 % (C*c*c) or L*L < c*(A*A-3*B):
                            continue
                        if (L-A)*L**2 < 5*C*c*c:
                            continue
                        if (B*B-3*A*C) % (C*L) or (A*A*B-9*A*C) % (C*L):
                            continue
                        results.add((c, A, B, C, d, L, m))
    return sorted(results)


def orbits(c, lower):
    out = set()
    W = ceil(1+7/lower)
    for n in norms(c):
        for A, B, C, d in shapes(n, W):
            if d % c:
                continue
            plus, minus = numerators(A, B, C, d)
            if minus <= 0 or minus*lower > 14*A*C:
                continue
            if plus % (2*C) or minus % (2*C):
                continue
            for L in range((A+1) | 1, int(A/lower)+1, 2):
                if L**3 % (C*c*c) or L*L <= c*(A*A-3*B) or minus > 14*L*C:
                    continue
                out.add((A, B, C, plus//(2*C), minus//(2*C), L))
    return sorted(out)


def mass(v):
    return Fraction(v[0], v[-1])


def cost(v):
    return Fraction(v[0]**2-3*v[1], v[-1]**2)


def double(c):
    left = orbits(c, Fraction(3, 10))
    largest = max(map(mass, left), default=0)
    assert largest <= Fraction(10, 21)
    right = orbits(c, Fraction(13, 105))
    print("Two triples", c, "orbit counts", len(left), len(right),
          "maximum first mass", largest)
    for v in left:
        for w in right:
            if mass(w) > mass(v) or c*(cost(v)+cost(w)) > 1:
                continue
            residual = 1-mass(v)-mass(w)
            if residual <= 0:
                continue
            for j in v[3:5]:
                for k in w[3:5]:
                    m = Fraction(j, v[-1])+Fraction(k, w[-1])
                    if m not in (5, 7):
                        continue
                    for f in range(max(5, int(1/residual)+1) | 1,
                                   int(2/residual)+1, 2):
                        g = 1/(residual-Fraction(1, f))
                        if g.denominator == 1 and g % 2 and (f == g or m == 7):
                            yield (c, v[:3], v[-1], w[:3], w[-1], f, int(g), int(m))


def run():
    s = single()
    print("One cubic orbit", s)
    assert s == [(13, 26, 117, 13, 1625, 65, 5)]
    d = sorted({row for c in conductors(22) for row in double(c)})
    print("Two cubic orbits", d)
    assert d == [(7, (10, 17, 1), 21, (5, 6, 1), 21, 7, 7, 5),
                 (7, (14, 49, 7), 35, (7, 14, 7), 35, 5, 5, 7)]


if __name__ == "__main__":
    run()
