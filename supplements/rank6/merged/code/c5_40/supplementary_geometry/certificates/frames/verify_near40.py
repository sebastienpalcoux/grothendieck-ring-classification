"""Check the proposed rank-18 modular datum for the C5+40 center factor.

Uses integer arithmetic in Q(sqrt(5)) and Z[zeta_30].
Run with Python 3 and no third-party packages.
"""
import json
from pathlib import Path
from fractions import Fraction
from itertools import combinations_with_replacement, permutations, product

RANK = 18
DEN = 90
E = [(0, 0) for _ in range(RANK)]
S = [E.copy() for _ in range(RANK)]

def set_entry(i, j, a, b=0):
    S[i][j] = S[j][i] = (a, b)

def mul(x, y):
    a, b = x
    c, d = y
    return a*c + 5*b*d, a*d + b*c

def check(condition, message):
    if not condition:
        raise ValueError(message)

for i in (0, 1):
    for j in (0, 1):
        set_entry(i, j, -20 if i == j else 20, 9)
    for j in (2, 3):
        set_entry(i, j, 0, 18)
    for j in range(4, RANK):
        first_row = 5 if j == 4 else 45 if j == 5 else 10
        set_entry(i, j, (-1)**i * first_row)
for i in (2, 3):
    for j in (2, 3):
        set_entry(i, j, -45 if i == j else 45, -9)
set_entry(4, 4, -35)
set_entry(4, 5, -45)
set_entry(5, 5, 45)
for j in range(6, RANK):
    set_entry(4, j, 20)
for i, j in product(range(6, RANK), repeat=2):
    same_twist = (i < 12) == (j < 12)
    set_entry(i, j, 70 if i == j else -20 if same_twist else 10)
twist = [0, 0, 24, 6, 0, 15] + [10]*6 + [20]*6
# Twist exponents use zeta = exp(2*pi*i/30).
# All S entries are stored as 90 times the entry.
for i, j in product(range(RANK), repeat=2):
    terms = [mul(S[i][h], S[h][j]) for h in range(RANK)]
    check(tuple(map(sum, zip(*terms))) == (DEN**2 * (i == j), 0), "S squared")

def add_root_term(poly, value, exponent):
    # sqrt(5) = zeta^6 + zeta^24 - zeta^12 - zeta^18.
    a, b = value
    poly[exponent % 30] += a
    for u, sign in ((6, 1), (24, 1), (12, -1), (18, -1)):
        poly[(exponent+u) % 30] += sign*b

phi30 = (1, 1, 0, -1, -1, -1, 0, 1, 1)
for i, j in product(range(RANK), repeat=2):
    relation = [0]*30
    for h in range(RANK):
        add_root_term(relation, mul(S[i][h], S[h][j]), twist[h])
    a, b = S[i][j]
    add_root_term(relation, (-DEN*a, -DEN*b), -twist[i]-twist[j])
    for m in range(29, 7, -1):
        c = relation[m]
        for l, coeff in enumerate(phi30):
            relation[m-8+l] -= c*coeff
    check(not any(relation), "S T S = T^-1 S T^-1")

def quotient_sum(values):
    a = b = Fraction(0)
    for h, value in enumerate(values):
        c, d = S[0][h]
        x, y = mul(value, (c, -d))
        norm = (c*c-5*d*d)*DEN**2
        a += Fraction(x, norm)
        b += Fraction(y, norm)
    return a, b

spectrum = set()
fusion = [[[0]*RANK for j in range(RANK)] for i in range(RANK)]
for i, j, k in combinations_with_replacement(range(RANK), 3):
    terms = [mul(mul(S[i][h], S[j][h]), S[k][h]) for h in range(RANK)]
    a, b = quotient_sum(terms)
    check(b == 0 and a.denominator == 1 and a >= 0, "Verlinde coefficient")
    spectrum.add(int(a))
    for u, v, w in permutations((i, j, k)):
        fusion[u][v][w] = int(a)
check(spectrum == {0, 1, 2, 3, 4, 5, 8, 9, 16, 18, 21, 64, 65, 72, 80, 81, 88},
      "Verlinde spectrum")
print("Verified rank 18, S^2 = (ST)^3 = I, and all nonnegative integral fusion coefficients.")

# Forgetful map to the proposed near-group ring: columns 0,...,4 are C5, column 5 is x.
forget = [[1, 0, 0, 0, 0, 0], [1, 0, 0, 0, 0, 8],
          [0, 1, 0, 0, 1, 8], [0, 0, 1, 1, 0, 8],
          [0, 0, 0, 0, 0, 1], [0, 0, 0, 0, 0, 9]] + [[0, 0, 0, 0, 0, 2]]*12
near = [[[0]*6 for j in range(6)] for i in range(6)]
for g in range(5):
    for h in range(5):
        near[g][h][(g+h) % 5] = 1
    near[g][5][5] = near[5][g][5] = 1
near[5][5] = [1, 1, 1, 1, 1, 40]
for i, j, h in product(range(RANK), range(RANK), range(6)):
    left = sum(fusion[i][j][k] * forget[k][h] for k in range(RANK))
    right = sum(forget[i][k] * forget[j][l] * near[k][l][h]
                for k, l in product(range(6), repeat=2))
    check(left == right, "forgetful ring homomorphism")
print("Verified the forgetful ring homomorphism to R(C5,40).")

# The source orders labels differently and divides S by its vacuum entry.
atlas = json.loads(Path(__file__).with_name("anyon_atlas_B18_02829.json").read_text())
atlas_order = [0, 4, *range(6, 18), 1, 3, 2, 5]
for i, u in enumerate(atlas_order):
    phase = Fraction(atlas["twist_phase_fractions"][i])
    check(30 * phase == twist[u], "Atlas twist")
    for j, v in enumerate(atlas_order):
        a, b = S[u][v]
        check(mul(atlas["S"][i][j], S[0][0]) == (2 * a, 2 * b), "Atlas S entry")

restricted = [[forget[u][i] for u in atlas_order] for i in range(6)]
check(sorted(restricted) == sorted(atlas["restriction"]), "Atlas restriction matrix")
check(sorted(restricted[:5]) == sorted(atlas["local_branching"]), "Atlas local branching")
check(restricted[0] == atlas["underlying_algebra"], "Atlas candidate algebra")
check(atlas["local_condensate"] == "B05-00014" and not atlas["guaranteed"], "Atlas status")
print("Matched B18-02829, its six restriction rows and its five local branching rows.")

# In the product with the pointed C5 factor let v be the transpose restriction of the
# vacuum, the required branching vector of a Lagrangian algebra. The pointed factor has
# S(g,h) = zeta_5^(-2gh)/sqrt(5) and T(g) = zeta_5^(g^2).
def cyclotomic_reduce(coefficients):
    coefficients = list(coefficients)
    for j in range(29, 7, -1):
        number = coefficients[j]
        for l, coefficient in enumerate(phi30):
            coefficients[j-8+l] -= number*coefficient
    return coefficients[:8]

for g, i in product(range(5), range(RANK)):
    coeff = forget[i][(-g) % 5]
    check(not coeff or (6*g*g + twist[i]) % 30 == 0, "T v = v")
    relation = [0]*30
    for h, j in product(range(5), range(RANK)):
        v = forget[j][(-h) % 5]
        a, b = S[i][j]
        add_root_term(relation, (v*a, v*b), -12*g*h)
    add_root_term(relation, (0, -DEN*coeff), 0)
    check(not any(cyclotomic_reduce(relation)), "S v = v")
print("The proposed Lagrangian branching vector is fixed by S and T.")
from math import gcd, lcm
from functools import lru_cache

@lru_cache(None)
def cyclotomic(n):
    """Coefficients of the monic cyclotomic polynomial, lowest term first."""
    f = [-1] + [0]*(n-1) + [1]
    for d in range(1, n):
        if n % d:
            continue
        q = cyclotomic(d)
        quotient = [0]*(len(f)-len(q)+1)
        for j in range(len(f)-len(q), -1, -1):
            a = f[j+len(q)-1]
            quotient[j] = a
            for k, c in enumerate(q):
                f[j+k] -= a*c
        check(not any(f), "exact cyclotomic division")
        f = quotient
    return tuple(f)

@lru_cache(None)
def cyclotomic_powers(n):
    """Coefficient vectors for every power 0,...,n-1 of a primitive root."""
    phi = cyclotomic(n)
    unit = [1] + [0]*(len(phi)-2)
    powers = []
    for _ in range(n):
        powers.append(tuple(unit))
        top = unit[-1]
        unit = [0] + unit[:-1]
        for j in range(len(unit)):
            unit[j] -= top*phi[j]
    return powers

def modular_indicators():
    answer = {}
    for i in range(RANK):
        weights = [[0, 0] for _ in range(30)]
        for j, k in product(range(RANK), repeat=2):
            a, b = mul(S[0][j], S[0][k])
            row = weights[(twist[j] - twist[k]) % 30]
            row[0] += a*fusion[i][j][k]
            row[1] += b*fusion[i][j][k]
        for n in range(1, 31):
            poly = [0]*30
            for exp, value in enumerate(weights):
                add_root_term(poly, value, n*exp)
            value = cyclotomic_reduce(poly)
            # Recover the two coefficients in 1 and sqrt(5) from the monomial basis.
            sqrtpoly = [0]*30
            add_root_term(sqrtpoly, (0, 1), 0)
            sqrtvec = cyclotomic_reduce(sqrtpoly)
            j = next(j for j in range(1, 8) if sqrtvec[j])
            b = Fraction(value[j], sqrtvec[j])
            a = value[0] - b*sqrtvec[0]
            check(value == [a+b*sqrtvec[0]] + [b*t for t in sqrtvec[1:]],
                  "indicator belongs to Q(sqrt(5))")
            answer[i, n] = (a/DEN**2, b/DEN**2)
    return answer

def rotation_test(ring, indicators):
    rank = len(ring)
    count = 0
    for i in range(rank):
        powers = [[int(j == 0) for j in range(rank)]]
        for n in range(1, 31):
            powers.append([sum(a*b for a, b in zip(powers[-1], ring[i][j]))
                           for j in range(rank)])
            # Store the power traces for cyclic rotation. The identity power has
            # trace equal to the dimension of the invariant-morphism space.
            traces = [(powers[n][0], 0)]
            for ell in range(1, n):
                g = gcd(n, ell)
                a = sum(powers[g][j]*indicators[j, n//g][0] for j in range(rank))
                b = sum(powers[g][j]*indicators[j, n//g][1] for j in range(rank))
                if b:
                    check((n//g) % 5 == 0, "rotation trace field")
                    if (ell//g) % 5 in (2, 3):
                        b = -b
                traces.append((a, b))
            L = lcm(n, 5)
            roots = cyclotomic_powers(L)
            for h in range(n):
                coefficients = [Fraction(0)]*len(roots[0])
                for ell, (a, b) in enumerate(traces):
                    shift = -ell*h*(L//n)
                    terms = [(0, a)]
                    if b:
                        terms.extend((j*(L//5), b if j in (1, 4) else -b)
                                     for j in (1, 4, 2, 3))
                    for offset, coeff in terms:
                        if not coeff:
                            continue
                        for j, c in enumerate(roots[(shift+offset) % L]):
                            if c:
                                coefficients[j] += coeff*c
                multiplicity = coefficients[0]/n
                check(not any(coefficients[1:]) and multiplicity.denominator == 1
                      and multiplicity >= 0, "cyclic rotation eigenspace")
                count += 1
    print(f"Checked {count} cyclic-rotation eigenvalue multiplicities of rank {rank}.")

near_ind = {}
for n in range(1, 31):
    for g in range(5):
        near_ind[g, n] = (int(g*n % 5 == 0), 0)
    # Factored twist identity for the noninvertible x.
    moment = 1 + 81*(-1)**n + 24*(2 if n % 3 == 0 else -1)
    u = Fraction(moment+32, 18)
    if n % 5:
        near_ind[5, n] = (4 + u*(1 if n % 5 in (1,4) else -1), 0)
    else:
        near_ind[5, n] = (20, u)
# These are the four numerical indicator ratios used to identify all simple labels
# in the adjoint factor, including their Frobenius--Schur signs.
indicators = modular_indicators()
expected_second = [1, 1, 1, 1, -1, -1] + [1]*12
check([indicators[i, 2] for i in range(RANK)] == [(n, 0) for n in expected_second],
      "second indicators in the adjoint modular datum")

# Adjunction for the algebra object 1 + B gives these Hom dimensions of free modules.
B, edges, pure = 1, (2, 3), 4
check(fusion[B][pure][pure] == 0, "the free module on the twist-one pure label")
for i in edges:
    check(fusion[B][i][pure] == 8 and fusion[B][i][i] == 65
          and fusion[B][i][0] == 0, "edge free-module multiplicities")
check(fusion[B][edges[0]][edges[1]] == 64, "distinct edge free modules")
rotation_test(fusion, indicators)
rotation_test(near, near_ind)
