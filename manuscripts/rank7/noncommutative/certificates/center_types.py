"""Verify the bounded induction-restriction list for the perfect candidate center."""
import json
from collections import defaultdict
from itertools import combinations_with_replacement, product
from fractions import Fraction
from math import gcd, isqrt

from pathlib import Path

from modular_datum import PHI, add, constant, entry, mul, root, scale

D = (300, 480)
DIMENSIONS = ((1, 0), (1, 3), (1, 3), (2, 3), (2, 3), (3, 6), (8, 12))
SCALAR = (1, 0, 0, 1, 1, 1, -1)
TRACE = (2, 1, 1, -1, -1, 0, 0)


def multiply(first, second):
    a, b = first
    c, d = second
    return a*c + b*d, a*d + b*c + b*d


def conjugate(value):
    a, b = value
    return a+b, -b


def field_trace(value):
    a, b = value
    return 2*a + b


def divide(first, second):
    denominator = multiply(second, conjugate(second))[0]
    return tuple(Fraction(entry, denominator) for entry in multiply(first, conjugate(second)))


def check_modular_indicator_sums(exterior):
    """Independently check center duality by the two Parseval sums."""
    vacuum = divide((1, 0), D)
    vacuum_second = (Fraction(-1, 6), Fraction(2, 15))
    groups = [
        [(vacuum, vacuum_second), (conjugate(vacuum), conjugate(vacuum_second))],
        [((Fraction(1, 5), 0), (Fraction(1, 5), 0)),
         ((Fraction(1, 4), 0), (Fraction(1, 2), 0)),
         ((Fraction(1, 20), 0), (Fraction(3, 10), 0))],
        []]
    multiplicities = {(1,0,0): 3, (5,1,1): 3, (3,1,1): 2, (9,2,2): 2, (4,1,1): 10}
    for triple, count in multiplicities.items():
        q = divide((1, 0), exterior[triple][-1])
        groups[2].extend([(q, conjugate(q))] * count)
    expected_norms = (Fraction(29, 450), Fraction(19, 50), Fraction(5, 9))
    expected_counts = (Fraction(1522, 225), Fraction(107, 25), Fraction(268, 45))
    for group, norm, count in zip(groups, expected_norms, expected_counts):
        squares = [multiply(value, value) for _, value in group]
        assert tuple(map(sum, zip(*squares))) == (norm, 0)
        fourths = [divide(multiply(sq, sq), multiply(q, q))
                   for (q, _), sq in zip(group, squares)]
        assert tuple(map(sum, zip(*fourths))) == (count, 0)
    assert sum(expected_norms) == 1 and sum(expected_counts) == 17
    print("The modular moment has squared norm one and exactly seventeen labels are self-dual.")


def check_restriction_moments(gram, tensor):
    """Check the full Gram matrix and the indicator moments using restrictions only."""
    data = json.loads(Path(__file__).with_name('modular_datum.json').read_text())
    restrictions = [(p, v, v, z, z, v + z, h) for p, h, v, z in data['restriction']]
    twists = data['twist_exponents']
    assert len(restrictions) == len(twists) == 29
    assert gram == [[sum(row[i] * row[j] for row in restrictions)
                     for j in range(7)] for i in range(7)]
    dimensions = [tuple(sum(n * pair[j] for n, pair in zip(row, DIMENSIONS))
                        for j in (0, 1)) for row in restrictions]
    # Recover 60*q from all four restriction coordinates.
    for (p, h, v, z), dimension in zip(data['restriction'], dimensions):
        beta, gamma = p + v - z, p - h + v + 3*z
        real = 30*p - 15*beta - 6*gamma
        radical = 2*(2*v + 2*beta + gamma - 5*p)
        assert divide(dimension, D) == (Fraction(real-radical, 60), Fraction(2*radical, 60))

    # Four times the twist-one projection of S e_B is fixed by S.
    beta = [p+v-z for p, h, v, z in data['restriction']]
    projection = [b if twist == 0 else 0 for b, twist in zip(beta, twists)]
    assert projection[:5] == [1, 1, 3, 0, -1] and not any(projection[5:])
    lower = data['lower_triangle']
    for i in range(len(twists)):
        terms = [scale(n, entry(data['entry_key'][lower[max(i,j)][min(i,j)]]))
                 for j, n in enumerate(projection) if n]
        assert add(*terms) == constant(60 * projection[i])
    # There are exactly seventeen singleton (restriction, twist) classes.
    # An alternating self-duality would force an even multiplicity on every
    # summand whose underlying simple has indicator +1.
    positive = (0, 1, 2, 5, 6)
    assert all(any(row[i] % 2 for i in positive) for row in restrictions)
    # The dimension-weighted indicator sum equals the sum over the
    # singleton classes below. The other classes must be mutual duals.
    classes = defaultdict(list)
    for i, (row, twist) in enumerate(zip(restrictions, twists)):
        classes[row, twist].append(i)
    assert all(len(group) in (1, 2) for group in classes.values())
    singletons = [group[0] for group in classes.values() if len(group) == 1]
    assert len(singletons) == 17
    for group in classes.values():
        assert [data['dual'][i] for i in group] == group[::-1]

    # The sum of all singleton restrictions equals A squared in the based ring.
    square = [sum(tensor[i][j][k] for i in positive for j in positive) for k in range(7)]
    assert square == [sum(restrictions[i][k] for i in singletons) for k in range(7)]
    assert square == [5, 16, 16, 17, 17, 33, 71]

    # Check saturation of the dimension-weighted indicator sum.
    singleton_dimension = tuple(sum(dimensions[i][j] for i in singletons) for j in (0, 1))
    vacuum = divide((1, 0), D)
    vacuum_second = divide(tuple(sum(DIMENSIONS[i][j] for i in (0, 1, 2, 5, 6))
                                 for j in (0, 1)), D)
    indicator_sum = divide(multiply(vacuum_second, vacuum_second), vacuum)
    assert divide(singleton_dimension, D) == indicator_sum == (Fraction(13, 15), Fraction(16, 15))
    total = add(constant(D[0]), scale(D[1], PHI))
    expected = {1: (1, 0, 0, 0, 0, 0, 0),
                2: (1, 1, 1, 0, 0, 1, 1),
                3: (1, 1, 1, 1, 1, 2, 4)}
    for power, indicators in expected.items():
        terms = [mul(root(power * twist), add(constant(a), scale(b, PHI)))
                 for twist, (a, b) in zip(twists, dimensions)]
        for i, indicator in enumerate(indicators):
            assert add(*(scale(row[i], term) for row, term in zip(restrictions, terms))) == scale(indicator, total)
    print("The twist-one projection, singleton tensor square, induction Gram matrix, and first three indicator vectors agree.")


def check_residual_multiplicities(exterior, gram):
    """Solve the remaining diagonal and mixed Gram equations by Galois orbit."""
    residual = {triple: values for triple, values in exterior.items() if values[1] == 0}
    by_reciprocal = {values[-1]: triple for triple, values in residual.items()}
    assert len(by_reciprocal) == len(residual)
    groups = set()
    for triple, (_, _, _, reciprocal) in residual.items():
        other = conjugate(reciprocal)
        if other not in by_reciprocal:
            other = tuple(-n for n in other)
        groups.add(tuple(sorted({triple, by_reciprocal[other]})))
    groups = sorted(groups)
    target = (gram[6][6], gram[6][1], gram[1][1])
    contributions = []
    for group in groups:
        contributions.append((sum(h*h for h, v, z in group),
                              sum(h*v for h, v, z in group),
                              sum(v*v for h, v, z in group)))
    limits = [min(t // w for t, w in zip(target, weights) if w)
              for weights in contributions]
    gram_count = 0
    possible = []
    for counts in product(*(range(limit+1) for limit in limits)):
        sums = tuple(sum(m*w[i] for m, w in zip(counts, contributions)) for i in range(3))
        if sums != target:
            continue
        gram_count += 1
        multiplicities = {triple: count for group, count in zip(groups, counts)
                          if count for triple in group}
        # Total square mass ten and vanishing fifth-primary moment bound
        # each remaining occurrence of a C-row character square by two.
        if any(residual[t][2]**2 > 2 for t in multiplicities):
            continue
        # The previously determined 1,Q,C,B,Y and four fourth-root labels
        # contribute D+D'+27*5+8*20 to 125 times N^C_CC.
        cubic = [field_trace(D) + 27*5 + 8*20, 0]
        for t, count in multiplicities.items():
            _, _, gamma, reciprocal = residual[t]
            for j in (0, 1):
                cubic[j] += count * gamma**3 * reciprocal[j]
        if not cubic[1] and cubic[0] % 125 == 0:
            possible.append(multiplicities)
    assert gram_count == 22
    fixed = {(1, 0, 0): 3, (5, 1, 1): 3, (3, 1, 1): 2, (9, 2, 2): 2}
    assert len(possible) == 2
    assert (fixed | {(4, 1, 1): 10}) in possible
    assert (fixed | {(4, 1, 1): 1, (12, 3, 3): 1}) in possible
    print("The residual Gram equations have 22 solutions; the fifth-root and Verlinde conditions leave two.")


def check_reduced_types(exterior, gram):
    """Reproduce the one-coordinate restriction calculation in the article."""
    constraints = {
        'Y': [(-1, 2), (1, -2)],
        'fourth': [(-1, 0), (1, 0)],
        'residual': [(0, -1), (0, 0), (0, 1)],
    }
    retained = {}
    for kind, weights in constraints.items():
        triples = set()
        for (beta, gamma), v in product(weights, range(isqrt(gram[1][1]) + 1)):
            z = v - beta
            h = 4*v - 3*beta - gamma
            if min(h, z) < 0 or (h, v, z) == (0, 0, 0):
                continue
            dimension = tuple(h*DIMENSIONS[6][j] + v*(2*DIMENSIONS[1][j] + DIMENSIONS[5][j])
                              + z*(2*DIMENSIONS[3][j] + DIMENSIONS[5][j]) for j in (0, 1))
            reciprocal = divide(D, dimension)
            if all(n.denominator == 1 for n in reciprocal):
                triples.add((h, v, z))
        assert triples == {triple for triple, (_, beta, gamma, _) in exterior.items()
                           if (beta, gamma) in weights}
        retained[kind] = triples
    assert retained['Y'] == {(1, 0, 1)}
    assert retained['fourth'] == {(7, 1, 2)}
    assert retained['residual'] == {(1, 0, 0), (5, 1, 1), (3, 1, 1), (9, 2, 2),
                                    (4, 1, 1), (12, 3, 3)}
    print("The one-coordinate calculation gives one Y, one fourth-root and six residual restriction types.")


def check_remaining_twists():
    """Recover the ten twists from their three moments and square-Galois orbits."""
    period, prime, generator = 43200, 43201, 23
    assert all(prime % d for d in range(2, isqrt(prime) + 1))
    powers = [pow(generator, j, prime) for j in range(period)]
    assert len(set(powers)) == period
    radical = (powers[period//5] + powers[-period//5]
               - powers[2*period//5] - powers[-2*period//5]) % prime
    assert radical**2 % prime == 5

    # For a primitive m-th root, orbit size is the order of the subgroup
    # of squares in the unit group modulo m. An orbit contains at most ten labels.
    orbits = []
    for e2, e3, e5 in product(range(7), range(4), range(3)):
        m = 2**e2 * 3**e3 * 5**e5
        size = 2**max(0, e2-3) * 3**max(0, e3-1) * (2*5**(e5-1) if e5 else 1)
        if size > 10:
            continue
        units = {j for j in range(m) if gcd(j, m) == 1}
        squares = {j*j % m for j in units}
        while units:
            rep = min(units)
            orbit = {rep*j % m for j in squares}
            assert len(orbit) == size
            units.difference_update(orbit)
            exponents = tuple(sorted(j*(period//m) for j in orbit))
            moments = tuple(sum(powers[n*j % period] for j in exponents) % prime
                            for n in (1, 2, 3))
            orbits.append((exponents, moments))
    orbits.sort(key=lambda item: (len(item[0]), item[0]))

    # Group multisets of at most five roots by their three simultaneous moments.
    partial = [defaultdict(list) for _ in range(6)]
    def collect(start, count, moments, indices):
        partial[count][moments].append(indices)
        for i in range(start, len(orbits)):
            exponents, values = orbits[i]
            size = count + len(exponents)
            if size > 5:
                break
            new_moments = tuple((x + y) % prime for x, y in zip(moments, values))
            collect(i, size, new_moments, indices + (i,))
    collect(0, 0, (0, 0, 0), ())

    # Every ordered list of whole orbits covering ten roots has one orbit
    # containing the fifth root. Removing it leaves sides of sizes ≤4 and ≤5.
    target = (-radical, radical, -2*radical)
    solutions = set()
    for i, (orbit, moments) in enumerate(orbits):
        remainder = tuple((x - y) % prime for x, y in zip(target, moments))
        for a in range(5):
            b = 10 - len(orbit) - a
            if not a <= b <= 5:
                continue
            for left, prefixes in partial[a].items():
                right = tuple((x - y) % prime for x, y in zip(remainder, left))
                for suffix in partial[b].get(right, ()):
                    for prefix in prefixes:
                        solutions.add(tuple(sorted(prefix + (i,) + suffix)))
    solution, = solutions
    actual = sorted(j for i in solution for j in orbits[i][0])
    expected = sorted((period//60)*k for k in (20, 40, 8, 8, 32, 32, 28, 28, 52, 52))
    assert actual == expected
    # A single label of residual type (12,3,3) would contribute nine copies.
    assert all(actual.count(exponent) < 9 for exponent in set(actual))
    print("The three moments leave a unique square-Galois-invariant multiset of ten twists.")


def main():
    # The center induction Gram matrix on the seven basis elements.
    gram = [[field_trace(multiply(x, y)) + SCALAR[i]*SCALAR[j] + TRACE[i]*TRACE[j]
             for j, y in enumerate(DIMENSIONS)] for i, x in enumerate(DIMENSIONS)]
    tensor = json.loads(Path(__file__).with_name('candidate.json').read_text())
    labels = range(7)
    dual = [next(j for j in labels if tensor[i][j][0]) for i in labels]
    assert [tensor[j][dual[j]][i] for i, j in ((1, 1), (2, 2), (5, 6), (6, 6))] == [1, 1, 9, 19]
    # FI(X_i) = direct sum of X_r X_i X_r^*. Compare with character inversion.
    assert gram == [[sum(tensor[r][i][s] * tensor[s][dual[r]][j]
                         for r, s in product(labels, repeat=2))
                     for j in labels] for i in labels]
    expected_exterior = {
        (1,0,0), (3,0,0), (1,0,1), (3,1,1), (4,1,1), (5,1,1), (6,1,1),
        (7,1,2), (9,2,2), (11,2,4), (14,2,4), (12,3,3), (15,3,3),
        (16,3,5), (25,5,6), (26,5,7)}
    # Each canonical simple has its own unit multiplicity, central character values
    # and dimension. Match all four invariants at once.
    canonical_signatures = {(1,1,1,(1,0)), (1,1,1,(89,144)),
                            (1,0,3,(60,96)), (2,3,0,(75,120))}
    exterior, canonical = {}, {}
    for p in range(3):
        for h in range(isqrt(gram[6][6]) + 1):
            for v in range(isqrt(gram[1][1]) + 1):
                for z in range(isqrt(gram[3][3]) + 1):
                    row = (p, v, v, z, z, v+z, h)
                    if not any(row):
                        continue
                    beta, gamma = p + v-z, p-h+v+3*z
                    dimension = tuple(sum(n*x[j] for n, x in zip(row, DIMENSIONS)) for j in (0, 1))
                    reciprocal = divide(D, dimension)
                    if any(k.denominator != 1 for k in reciprocal):
                        continue
                    if p:
                        signature = (p, beta, gamma, dimension)
                        if signature not in canonical_signatures:
                            continue
                        assert signature not in canonical
                        canonical[signature] = row
                    elif beta*beta <= 5 and gamma*gamma <= 14:
                        exterior[h,v,z] = (row, beta, gamma, reciprocal)
    assert set(exterior) == expected_exterior
    check_reduced_types(exterior, gram)
    assert [triple for triple, (_, beta, gamma, _) in exterior.items()
            if beta * gamma == -2] == [(1, 0, 1)]
    # At each of i and -i, two beta=-1 labels have normalized dimensions
    # summing to 1/2. Check all pairs, allowing the same restriction twice.
    dimensions_at_fourth_roots = {
        triple: divide((1, 0), reciprocal)
        for triple, (_, beta, _, reciprocal) in exterior.items() if beta == -1}
    possible_pairs = []
    for left, right in combinations_with_replacement(dimensions_at_fourth_roots, 2):
        values = (dimensions_at_fourth_roots[left], dimensions_at_fourth_roots[right])
        if tuple(map(sum, zip(*values))) == (Fraction(1, 2), 0):
            possible_pairs.append((left, right))
    assert possible_pairs == [((7, 1, 2), (7, 1, 2))]
    assert set(canonical) == canonical_signatures
    assert {(row[6], row[1], row[3]) for row in canonical.values()} == {
        (0,0,0), (8,2,2), (5,1,2), (7,2,1)}
    full_gram = [row[:] for row in gram]
    removed = list(canonical.values()) + [exterior[1,0,1][0]] + [exterior[7,1,2][0]]*4
    for row in removed:
        for i, left in enumerate(row):
            for j, right in enumerate(row):
                gram[i][j] -= left*right
    assert (gram[6][6], gram[6][1], gram[1][1]) == (418,97,23)
    print("Induction possibilities with zero unit coefficient; h,v,z, beta, gamma, 1/q in basis (1,phi)")
    for triple, (_, beta, gamma, reciprocal) in sorted(exterior.items()):
        print(*triple, beta, gamma, tuple(int(x) for x in reciprocal))
    print("Residual Gram in coordinates h,v:", (418,97,23))
    check_residual_multiplicities(exterior, gram)
    check_modular_indicator_sums(exterior)
    check_restriction_moments(full_gram, tensor)
    check_remaining_twists()


if __name__ == "__main__":
    main()
