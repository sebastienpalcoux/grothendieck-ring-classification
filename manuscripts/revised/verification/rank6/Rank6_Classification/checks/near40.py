"""Exact companion to the sections on the center of C5 + 40.

Python 3.10 or later, standard library.  This file uses the displayed
modular matrix. Its conclusions about representations are arithmetic checks
of the proof, independent of the near-group construction.
"""

from functools import lru_cache
from itertools import combinations_with_replacement, permutations, product
from math import gcd, prod

if not __debug__:
    raise RuntimeError("Run without -O. The checks use assertions.")


def check(test, detail=""):
    if not test:
        raise ValueError(detail)


# Q[z], z = exp(2 pi i/30), with a common denominator and increasing powers.
PHI30 = (1, 1, 0, -1, -1, -1, 0, 1, 1)


class K:
    __slots__ = ("v", "d")

    def __init__(self, coefficients, denominator=1):
        v = list(coefficients) if not isinstance(coefficients, int) else [coefficients]
        while len(v) > 8:
            a = v.pop()
            if a:
                for i, b in enumerate(PHI30[:-1], -8):
                    v[i] -= a * b
        g = gcd(*v, denominator)
        if denominator < 0:
            g = -g
        check(denominator)
        self.v = tuple(x // g for x in v) + (0,) * (8 - len(v))
        self.d = denominator // g

    def __bool__(self):
        return any(self.v)

    def integer(self):
        check(self.d == 1 and not any(self.v[1:]), self)
        return self.v[0]

    def __repr__(self):
        return f"{self.v}/{self.d}"

    def __hash__(self):
        if self.d == 1 and not any(self.v[1:]):
            return hash(self.v[0])
        return hash((self.v, self.d))

    def __eq__(self, b):
        if isinstance(b, int):
            return self.d == 1 and self.v[0] == b and not any(self.v[1:])
        if not isinstance(b, K):
            return NotImplemented
        return self.d == b.d and self.v == b.v

    def __neg__(self):
        return K((-x for x in self.v), self.d)

    def __add__(self, b):
        if isinstance(b, int):
            if not b:
                return self
            b = K(b)
        if not isinstance(b, K):
            return NotImplemented
        return K((x * b.d + y * self.d for x, y in zip(self.v, b.v)), self.d * b.d)

    __radd__ = __add__

    def __sub__(self, b):
        return self + (-b)

    def __rsub__(self, b):
        return -self + b

    def __mul__(self, b):
        if isinstance(b, int):
            return K((x * b for x in self.v), self.d)
        if not isinstance(b, K):
            return NotImplemented
        if not self or not b:
            return ZERO
        v = [0] * 15
        for i, x in enumerate(self.v):
            if x:
                for j, y in enumerate(b.v):
                    v[i + j] += x * y
        return K(v, self.d * b.d)

    __rmul__ = __mul__

    def __truediv__(self, b):
        if isinstance(b, int):
            return K(self.v, self.d * b)
        if not isinstance(b, K):
            return NotImplemented
        return self * inverse(b)

    def __rtruediv__(self, b):
        return b * inverse(self)

    def __pow__(self, n):
        if n < 0:
            return inverse(self) ** (-n)
        if n == 0:
            return ONE
        if n == 1:
            return self
        t = self ** (n // 2)
        return t * t * self if n % 2 else t * t

    def gal(self, a):
        return sum((v * root(a * i) for i, v in enumerate(self.v) if v), ZERO) / self.d


@lru_cache(None)
def inverse(t):
    u = prod(t.gal(a) for a in [7, 11, 13, 17, 19, 23, 29])
    v = u * t
    check(v and not any(v.v[1:]), t)
    return K([x * v.d for x in u.v], u.d * v.v[0])


ZERO = K(0)
ONE = K(1)
ROOTS = tuple(K((0,) * i + (1,)) for i in range(30))


def root(i):
    return ROOTS[i % 30]


sqrt5 = 1 + 2 * (root(6) + root(-6))
d = 20 + 9 * sqrt5
check(sqrt5 * sqrt5 == 5 and d * d == 5 + 40 * d)


def diag(v):
    return [[a if i == j else ZERO for j in range(len(v))] for i, a in enumerate(v)]


def eye(n):
    return diag([ONE] * n)


def mat(a, b):
    cols = list(zip(*b))
    return [
        [sum((x * y for x, y in zip(row, col) if x and y), ZERO) for col in cols]
        for row in a
    ]


def mm(a, *others):
    for b in others:
        a = mat(a, b)
    return a


def tr(a):
    return sum(row[i] for i, row in enumerate(a))


def modular():
    r = sqrt5
    lead = [
        [9 * r - 20, 9 * r + 20, 18 * r, 18 * r, 5, 45],
        [9 * r + 20, 9 * r - 20, 18 * r, 18 * r, -5, -45],
        [18 * r, 18 * r, -45 - 9 * r, 45 - 9 * r, 0, 0],
        [18 * r, 18 * r, 45 - 9 * r, -45 - 9 * r, 0, 0],
        [5, -5, 0, 0, -35, -45],
        [45, -45, 0, 0, -45, 45],
    ]
    cols = [10, -10, 0, 0, 20, 0]

    def entry(i, j):
        if i < 6 and j < 6:
            return lead[i][j]
        if min(i, j) < 6:
            return cols[min(i, j)]
        if i == j:
            return 70
        return -20 if (i < 12) == (j < 12) else 10

    rows = range(18)
    s = [[ONE * entry(i, j) / 90 for j in rows] for i in rows]
    check(mat(s, s) == eye(18), "S squared")
    exp = [0, 0, -6, 6, 0, 15] + [10] * 6 + [-10] * 6
    t = diag(list(map(root, exp)))
    inv = diag([root(-j) for j in exp])
    check(mm(s, t, s) == mm(inv, s, inv), "twist relation")
    f = [[[0] * 18 for _ in rows] for _ in rows]
    for i, j, k in combinations_with_replacement(rows, 3):
        v = sum(s[i][h] * s[j][h] * s[k][h] / s[0][h] for h in rows).integer()
        check(v >= 0, (i, j, k, v))
        for a, b, c in set(permutations((i, j, k))):
            f[a][b][c] = v
    check([f[j][j][2] for j in range(1, 18)] == [64, 64, 65, 1, 81] + [4] * 12)
    check(f[2][2] == [1, 65, 64, 65, 8, 72] + [16] * 12)
    check(f[4][4] == [1, 0, 1, 1, 0, 0] + [1] * 12)
    check(f[1][1][4] == 8 and f[1][1][1] == 64)
    for i, j in product([2, 3], repeat=2):
        check(f[1][i][j] == 64 + (i == j) and f[1][i][4] == 8)
    # Forgetful map to the six simple classes.
    target = [
        [1, 0, 0, 0, 0, 0],
        [1, 0, 0, 0, 0, 8],
        [0, 1, 0, 0, 1, 8],
        [0, 0, 1, 1, 0, 8],
    ]
    target += [[0] * 5 + [j] for j in [1, 9] + [2] * 12]
    for i, j in product(rows, repeat=2):
        v, w = target[i], target[j]
        out = [
            v[5] * w[5] + sum(v[g] * w[(k - g) % 5] for g in range(5)) for k in range(5)
        ]
        out.append(sum(v[:5]) * w[5] + sum(w[:5]) * v[5] + 40 * v[5] * w[5])
        check(out == [sum(f[i][j][k] * target[k][g] for k in rows) for g in range(6)])
    return s, exp, f


S, EXP, N = modular()
I = range(18)


@lru_cache(None)
def indicator(r, X):
    # Return the generalized indicator at all insertions (k,1).
    a = [
        sum(S[0][j] * N[i][j][X] * root(r * (EXP[i] - EXP[j])) for j in I if N[i][j][X])
        for i in I
    ]
    return [sum(S[k][i] * a[i] for i in I) for k in I]


def arithmetic():
    check([indicator(2, i)[0] for i in I] == [1] * 4 + [-1, -1] + [1] * 12)
    w = [sum(S[i][j] * root(2 * EXP[j]) * S[0][j] for j in I) for i in I]
    expect = [
        K(103) / 810 - sqrt5 / 18,
        K(103) / 810 + sqrt5 / 18,
        K(1) / 5,
        K(1) / 5,
        K(16) / 81,
        0,
    ] + [K(1) / 81] * 12
    check([v * v.gal(-1) for v in w] == expect)
    check((indicator(2, 1)[1], indicator(3, 1)[0]) == (-8, 16))
    exps = [15, None, -3, 3, None, None] + [-10] * 6 + [10] * 6
    for k, v in enumerate(exps):
        if v is not None:
            check(indicator(2, 4)[k] * root(EXP[k]) == root(v))
    check(indicator(3, 4)[5] == 3)
    print(
        "The modular relations, 18-label tensor, restriction and indicator values agree."
    )


def moments(nodes, sums):
    """Invert a Vandermonde matrix using Lagrange interpolation."""
    out = []
    for i, x in enumerate(nodes):
        p = [ONE]
        for j, y in enumerate(nodes):
            if j == i:
                continue
            p = [(u - y * v) / (x - y) for u, v in zip([ZERO] + p, p + [ZERO])]
        out.append(sum(u * v for u, v in zip(p, sums)))
    return out


a, b, c, e = -3, 3, -10, 10


def fixed_spaces(patterns):
    """Dot products in the order C, T, H inverse from the product-one triple."""
    from collections import Counter

    def multiplicities(labels, y, power):
        # The balanced spectra of T or H use the power-th roots of theta_y.
        # Work with exponents modulo 30 * power. The determinant is the
        # (6 // power)-th power of the determinant of the generator C.
        m = len(labels)
        options = [
            candidate
            for candidate in combinations_with_replacement(range(power), m)
            if max(candidate.count(i) for i in range(power))
            - min(candidate.count(i) for i in range(power))
            <= 1
            and (EXP[y] * m + 30 * sum(candidate) - 6 * sum(labels)) % (30 * power) == 0
        ]
        check(len(options) == 1, (labels, y, power, options))
        return Counter(options[0])

    def overlap(first, second):
        return tuple(sum(p[x] * q[x] for x in p) for p, q in zip(first, second))

    edges = [(1, 2, 3), (1, 2, 3), (1, 1, 2)]
    expected = [
        [],
        [(1, 1, 2), (1, 1, 2), (0, 0, 1)],
        edges,
        edges,
        [(1, 2, 2), (1, 2, 2), (0, 0, 1)],
        [(2, 2, 4), (2, 2, 4), (0, 2, 2)],
    ] + [[] for _ in range(12)]
    for y, parts in enumerate(patterns):
        spectra = [
            (
                Counter(labels),
                multiplicities(labels, y, 3),
                multiplicities(labels, y, 2),
            )
            for _, labels in parts
        ]
        pairs = []
        for i, s in enumerate(spectra):
            d = len(parts[i][1])
            check(sum(overlap(s, s)) == d * d + 2)
            for j in range(i + 1, len(parts)):
                entry = overlap(s, spectra[j])
                check(sum(entry) == d * len(parts[j][1]))
                pairs.append(entry)
        check(pairs == expected[y], (y, pairs))
    print("Ordered fixed-space dimensions and all parabolic extension counts agree.")


def braid_three():
    h = moments(
        [root(j) for j in (a, b, c, e)], [sum(root(j) for j in (a, b, c, e)), -1, 0, 1]
    )
    check(-((h[0] * root(2 * a)) ** 2) == (65 - 29 * sqrt5) / 10)
    tor = (6, -6, c, e)
    ht = moments([root(j) for j in tor], [sum(root(j) for j in tor), -1, 0, 1])
    check(-((ht[0] * root(12)) ** 2) == (25 - 11 * sqrt5) / 2)
    patterns = [
        [],
        [(8, (a, b, c, e)), (4, (c,)), (4, (e,))],
        [(8, (a, c, e)), (4, (b, c)), (4, (b, e))],
        [(8, (b, c, e)), (4, (a, c)), (4, (a, e))],
        [(1, (15, a, b, c, e)), (5, (c,)), (5, (e,))],
        [(8, (a, b, c, e)), (1, (a, b)), (10, (c, e))],
        *([[(2, (a, b, c))]] * 6),
        *([[(2, (a, b, e))]] * 6),
    ]
    fixed_spaces(patterns)
    channels = [15, None, a, b, None, None] + [c] * 6 + [e] * 6
    for y, parts in enumerate(patterns):
        spectrum = [channels[i] for i in I for _ in range(N[4][4][i] * N[i][4][y])]
        check(
            sorted(spectrum) == sorted(v for n, t in parts for v in t for _ in range(n))
        )
        for count, labels in parts:
            check((sum(labels) * 6 - EXP[y] * len(labels)) % 30 == 0)
    print(
        "The three-strand restrictions and the four-dimensional projector trace agree."
    )


def five_block(output):
    """Use the positively rescaled eigenlines, so entries are in Q(zeta_30)."""
    labels = [(i, k) for k, L in output.items() for i in L]
    n = len(labels)
    A = diag([root(i) for i, k in labels])
    D = diag([root(k) for i, k in labels])
    J = [[ZERO] * n for _ in labels]
    B = [[ZERO] * n for _ in labels]
    t = root(1) + root(-1)
    (x, y), factor = (
        ((b, e), t**3 + t**2 - 3 * t - 3)
        if n == 12
        else (((c, b), (t + 1) ** 2) if c in output else ((b, e), (t + 1) ** 2))
    )
    for v, (i, k) in enumerate(labels):
        scale = factor if (i, k) == (x, y) else 1 / factor if (i, k) == (y, x) else ONE
        negative = i == k or {i, k} == {b, e} or (n == 7 and {i, k} == {b, c})
        J[labels.index((k, i))][v] = -scale if negative else scale
    probability = {}
    for k, L in output.items():
        rhs = (
            [0, root(sum(L) - k)]
            if len(L) == 2
            else [-1, 0, sum(root(i - k) for i in L)]
        )
        h = moments([root(-i) for i in L], rhs)
        p = [(1 + u) / 2 for u in h]
        check(sum(p) == 1 and all(p))
        probability[k] = dict(zip(L, p))
        H = [[2 * v - (i == j) for j, v in enumerate(p)] for i in range(len(L))]
        ak = diag([root(i) for i in L])
        bk = mm(H, ak, H)
        check(mm(ak, bk, ak) == [[root(k) * u for u in row] for row in H])
        for i, j in product(range(len(L)), repeat=2):
            B[labels.index((L[i], k))][labels.index((L[j], k))] = bk[i][j]
    # The norm at (i,k) is n_k p_{i|k}; the reversal preserves it.
    weights = {a: ONE}
    for _ in range(4):
        for i, k in labels:
            if k in weights:
                ell = J[labels.index((k, i))][labels.index((i, k))]
                v = weights[k] * probability[k][i] / (probability[i][k] * ell**2)
                check(weights.setdefault(i, v) == v)
    check(len(weights) == len(output))
    unit = eye(n)
    check(mat(J, J) == unit and mm(J, A, J) == D)
    C = mm(J, B, J)
    gens = [A, B, C, D]
    for j in range(1, 4):
        for i in range(j):
            U, V = gens[i], gens[j]
            check(mm(U, V, U) == mm(V, U, V) if j == i + 1 else mat(U, V) == mat(V, U))
    R = mm(A, B, C, D)
    check(mm(R, A, B, C, A, B, A) == J)
    check(mm(R, R, R, R, R) == unit and mm(R, D, C, B, A) == unit)
    check(mat(A, A) == mm(C, D, C, D, C, D))
    return tr(R), tr(mat(R, R)), tr(J)


def braid_five():
    models = [
        {a: (a, c, e), b: (b, c, e), c: (a, b, c), e: (a, b, e)},
        {a: (b, c), b: (a, c), c: (a, b, c)},
        {a: (b, e), b: (a, e), e: (a, b, e)},
    ]
    values = list(map(five_block, models))
    check(
        [8 * x + 4 * y + 4 * z for x, y, z in zip(*values)]
        == [12 - 4 * sqrt5, 12 + 4 * sqrt5, -40]
    )
    print(
        "The sizes 12,7,7 obey all sphere relations, the half twist and both rotation traces."
    )


# Local spectra for B, E_i, V, P_i, Q_i and U.
# Adapted from data by Sébastien Palcoux under CC BY 4.0.
# Rows after each multiplicity record s, r^{-1}, a^{-1} after normalization.
TORUS = {
    1: (
        "10 01 100 0010; 2 10 100 1000; 16 11 011 1010; 10 12 111 1101; 18 21 111 0111",
        "9 11 101 010001; 8 44 323 211211; 10 55 343 221212",
    ),
    2: (
        "16 11 110 000101; 18 21 111 110100; 5 23 122 111101; 5 23 212 110111; 1 43 223 111112",
        "8 11 011 100001; 8 44 233 121211; 10 55 433 221212",
    ),
    3: (
        "8 11 110 110000; 8 44 332 111212; 10 55 334 221212",
        "16 11 011 010100; 18 12 111 100101; 5 32 212 111101; 5 32 221 110111; 1 34 322 121111",
    ),
    4: ("8 01 100 1", "4 11 110 10100; 4 11 011 10010; 8 22 121 01111"),
    5: (
        "20 22 112 110101; 4 22 121 011101; 4 22 211 010111; 8 44 332 211211",
        "4 22 112 011101; 4 22 121 010111; 20 22 211 110101; 8 44 233 211211",
    ),
    6: ("5 33 222 110211; 1 66 444 322212", "3 33 222 210111; 3 54 333 121212"),
    12: ("3 33 222 211101; 3 45 333 121212", "5 33 222 111201; 1 66 444 321222"),
}


def in_base(terms):
    """A sum in Q(xi), xi=zeta_360. Use 1,xi,...,xi^11 over Q(z)."""
    coeffs = [ZERO] * 12
    for v, exp in terms:
        k, r = divmod(exp, 12)
        coeffs[r] += root(k) * v
    check(not any(coeffs[1:]), coeffs)
    return coeffs[0]


@lru_cache(None)
def surgery(n, y):
    return [sum(S[i][j] * S[j][y] * root(-n * EXP[j]) for j in I) for i in I]


def trace_torus(signature, y):
    m = sum(12 // n for n in signature) // 12
    u = [surgery(n, 0 if a else y) for a, n in enumerate(signature)]
    return sum(
        root(-m * EXP[i]) * S[0][i] ** (2 - len(u)) * prod(row[i] for row in u)
        for i in I
    )


def pair(v, w):
    return sum(i * j for i, j in zip(v, w)) - sum(v[:2]) * sum(w[:2])


def difference(v, w):
    return tuple(i - j for i, j in zip(v, w))


def compatible(v, angles):
    return sum(i * j for i, j in zip(v, angles)) % 360 == 0 and pair(v, v) in (0, 2)


def verify_factor(v, angles):
    n = sum(v[:2])
    check(n == sum(v[2:5]) == sum(v[5:]) and n > 0 and len(v) == len(angles), v)
    check(compatible(v, angles) and pair(v, v) == 2, v)
    for r in range(1, n // 2 + 1):
        pieces = [
            [p for p in product(*(range(min(x, r) + 1) for x in row)) if sum(p) == r]
            for row in (v[:2], v[2:5], v[5:])
        ]
        for u, h, l in product(*pieces):
            w = u + h + l
            if sum(i * j for i, j in zip(w, angles)) % 360:
                continue
            check(
                not (compatible(w, angles) and compatible(difference(v, w), angles)),
                (v, w),
            )


def torus(y):
    data = TORUS[min(y, 6) if y < 12 else 12]
    d0 = EXP[y] % 30
    rows = [N[i][i][y] for i in I]
    cen = [
        in_base([(indicator(2, i)[0] * indicator(2, i)[y], 6 * d0)]).integer()
        for i in I
    ]
    totals = [[] for _ in range(4)]
    for sign, line in enumerate(data):
        dims = [(h + (-1) ** sign * m) // 2 for h, m in zip(rows, cen)]
        check(all(h >= abs(m) and (h - m) % 2 == 0 for h, m in zip(rows, cen)))
        exps = sorted({EXP[j] % 30 for j in I if dims[j]})
        target = [sum(dims[j] for j in I if EXP[j] % 30 == k) for k in exps]
        angles = [90 * sign, 180 + 90 * sign] + [-60 * (sign + 2 * i) for i in range(3)]
        angles += [d0 - 12 * k for k in exps]
        factors = []
        for part in line.split(";"):
            count, x, t, a0 = part.split()
            v = tuple(map(int, x + t + a0))
            verify_factor(v, angles)
            check(all(pair(v, w) == 0 for _, w in factors), (y, v, factors))
            factors.append((int(count), v))
        total = [sum(count * v[i] for count, v in factors) for i in range(len(angles))]
        check(total[5:] == target, (y, sign, target, total))
        for v, ang in zip(total[:2], angles[:2]):
            totals[0].append((v, ang + 3 * d0))
            totals[1].append((v, 2 * ang + 6 * d0))
        for v, ang in zip(total[2:5], angles[2:5]):
            totals[2].append((v, -ang + 2 * d0))
            totals[3].append((v, -2 * ang + 4 * d0))
    for terms, sig in zip(totals, [(4, 4, 2), (2, 2, 2, 2), (6, 3, 2), (3, 3, 3)]):
        check(
            in_base(terms) == trace_torus(sig, y),
            (y, sig, in_base(terms), trace_torus(sig, y)),
        )


def tori():
    for y in range(1, 18):
        torus(y)
    print(
        "All 34 nonvacuum sectors pass the Seifert traces, local spectra and rigidity tests."
    )


if __name__ == "__main__":
    arithmetic()
    braid_three()
    braid_five()
    tori()
