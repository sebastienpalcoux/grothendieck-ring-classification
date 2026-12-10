"""Enumerate character and trace frames in the temporary U_0,...,U_6 order."""

from dataclasses import dataclass
from fractions import Fraction
from itertools import combinations_with_replacement, permutations, product
from math import gcd, isqrt, lcm

INDICES = range(7)
DUAL = (0, 1, 2, 3, 4, 6, 5)


def squarefree_part(n):
    """Return the positive squarefree representative of the squareclass of n."""
    return next(d for d in range(1, n + 1)
                if n % d == 0 and isqrt(n // d) ** 2 == n // d)


def quadratic_discriminants(limit):
    result = []
    for m in range(2, limit + 1):
        if squarefree_part(m) == m:
            disc = m if m % 4 == 1 else 4*m
            if disc <= limit:
                result.append(disc)
    return tuple(sorted(result))


DISCRIMINANTS = quadratic_discriminants(33)


def dot(left, right):
    return sum(x * y for x, y in zip(left, right))


def rational_sqrt(value):
    if value < 0:
        return None
    root = Fraction(isqrt(value.numerator), isqrt(value.denominator))
    return root if root * root == value else None


def admissible_conductors(b, f):
    squarefree = squarefree_part(f)
    mass = 1 - Fraction(1, f) - Fraction(2, b)
    common = lcm(b, f)
    return tuple(c for c in DISCRIMINANTS
                 if c % squarefree == 0
                 and mass**2 <= Fraction(1, c) + Fraction(
                     4, max(11*c, squarefree_part(c*f) * common**2)))


def character_rows(norm, unit_value, sorted_fixed):
    """List integral rows of prescribed squared norm, constant on the dual pair."""
    other_norm = norm - unit_value**2
    pair_bound = isqrt(other_norm // 2)
    for pair_value in range(-pair_bound, pair_bound + 1):
        fixed_norm = other_norm - 2 * pair_value**2
        bound = isqrt(fixed_norm)
        for fixed in combinations_with_replacement(range(-bound, bound + 1), 4):
            if dot(fixed, fixed) == fixed_norm:
                orders = [fixed] if sorted_fixed else sorted(set(permutations(fixed)))
                for order in orders:
                    yield (unit_value, *order, pair_value, pair_value)


@dataclass
class Frame:
    b: int
    f: int
    scalar: tuple
    trace: tuple
    direction: tuple
    projection: tuple
    gram: tuple

    @property
    def mass(self):
        return 1 - Fraction(1, self.f) - Fraction(2, self.b)

    @property
    def norm(self):
        return dot(self.direction, self.direction)

    def averaged_triple(self, i, j, k):
        """Return the constant and slope of the symmetrized based trace."""
        a, w, t, g = self.projection, self.direction, self.trace, self.gram
        matrix_trace = (t[i]*g[DUAL[j]][k] + t[j]*g[DUAL[i]][k]
                        + t[k]*g[DUAL[i]][j] - t[i]*t[j]*t[k])
        constant = (self.mass * a[i]*a[j]*a[k]
                    + (a[i]*w[j]*w[k] + a[j]*w[i]*w[k] + a[k]*w[i]*w[j]) / self.norm
                    + Fraction(self.scalar[i]*self.scalar[j]*self.scalar[k], self.f)
                    + Fraction(matrix_trace, 2 * self.b))
        return constant, Fraction(w[i]*w[j]*w[k], self.norm) / self.mass


def enumerate_projection_frames(b, f):
    """Independent enumeration using rational lengths and their square-root ratios."""
    mass = 1 - Fraction(1, f) - Fraction(2, b)
    for scalar in character_rows(f, 1, sorted_fixed=True):
        for trace in character_rows(2*b, 2, sorted_fixed=False):
            pairs = list(zip(scalar[1:5], trace[1:5]))
            if pairs != sorted(pairs) or dot(scalar, trace):
                continue
            a = tuple(((i == 0) - Fraction(scalar[i], f) - Fraction(trace[i], b)) / mass
                      for i in INDICES)
            choices = []
            for i in range(1, 6):
                skew_norm = b if i == 5 else 0
                possible = []
                for length in range(b):
                    if (length - trace[i] - skew_norm) % 2 or 2*length < trace[i]**2 + skew_norm:
                        continue
                    fraction = 1 - Fraction(length, b) - Fraction(scalar[i]**2, f) - mass*a[i]**2
                    if fraction > 0:
                        possible.append((length, fraction))
                choices.append(possible)
            for selection in product(*choices):
                lengths, fractions = zip(*selection)
                triples = list(zip(scalar[1:5], trace[1:5], lengths))
                if triples != sorted(triples) or 2 + sum(lengths) + lengths[-1] != 4*b:
                    continue
                ratios = [rational_sqrt(p / fractions[0]) for p in fractions]
                if None in ratios:
                    continue
                multiple = lcm(*(ratio.denominator for ratio in ratios))
                entries = [int(multiple * ratio) for ratio in ratios]
                w = (0, *entries, entries[-1])
                if dot(w, scalar) or dot(w, trace):
                    continue
                norm = dot(w, w)
                gram = tuple(tuple(b*((i == j) - Fraction(scalar[i]*scalar[j], f)
                                      - mass*a[i]*a[j] - Fraction(w[i]*w[j], norm))
                                   for j in INDICES) for i in INDICES)
                if all(entry.denominator == 1 for row in gram for entry in row):
                    yield Frame(b, f, scalar, trace, w, a, gram)

def enumerate_frames(b, f):
    """Find the positive integral direction along with the two character rows."""
    A = b*f - b - 2*f
    mass = Fraction(A, b*f)
    for scalar in character_rows(f, 1, sorted_fixed=True):
        for trace in character_rows(2*b, 2, sorted_fixed=False):
            pairs = list(zip(scalar[1:5], trace[1:5]))
            if pairs != sorted(pairs) or dot(scalar, trace):
                continue

            def form(i, j):
                return (b*(b-2)*scalar[i]*scalar[j]
                        + b*(scalar[i]*trace[j] + trace[i]*scalar[j])
                        + f*trace[i]*trace[j])

            options = []
            for i in range(1, 6):
                allowed = []
                for r in range(1, isqrt(b*A) + 1):
                    quotient, rem = divmod(form(i,i) + r*r, A)
                    L = b - quotient
                    skew = b if i == 5 else 0
                    if not rem and 0 <= L < b and (L-trace[i]-skew) % 2 == 0 and 2*L >= trace[i]**2+skew:
                        allowed.append((L,r))
                options.append(allowed)
            for selection in product(*options):
                lengths, values = zip(*selection)
                triples = list(zip(scalar[1:5], trace[1:5], lengths))
                r = (0, *values, values[-1])
                if triples != sorted(triples) or dot(r,r) != b*A or dot(r,trace) or dot(r,scalar):
                    continue
                if any((form(i,j)+r[i]*r[j]) % A for i in range(1,7) for j in range(1,i)):
                    continue
                gram = tuple(tuple(trace[j] if i == 0 else trace[i] if j == 0 else
                                   b*(i == j) - (form(i,j)+r[i]*r[j])//A
                                   for j in INDICES) for i in INDICES)
                a = tuple(((i == 0) - Fraction(scalar[i], f) - Fraction(trace[i], b)) / mass
                          for i in INDICES)
                divisor = gcd(*values)
                direction = tuple(value // divisor for value in r)
                yield Frame(b, f, scalar, trace, direction, a, gram)
