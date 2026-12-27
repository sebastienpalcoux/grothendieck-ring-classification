"""Arithmetic shared by the independent checks on the quartic centers.

All exact identities with rational coefficients have denominators
cleared. Arithmetic is in Z[z]/(z^16-z^8+1). Reduction at a split
prime is used either to reject candidates or to propose answers.
"""

import json
from functools import cache, lru_cache
from itertools import product
from math import gcd, isqrt
from pathlib import Path

if not __debug__:
    raise RuntimeError("Use Python with assertions enabled")


def dot(u, v):
    assert len(u) == len(v)
    return sum(a * b for a, b in zip(u, v))


def transpose(A):
    return tuple(zip(*A))


def eye(n):
    return tuple(tuple(int(j == i) for i in range(n)) for j in range(n))


def add(u, v):
    return tuple(a + b for a, b in zip(u, v))


def sub(u, v):
    return tuple(a - b for a, b in zip(u, v))


def mv(A, x):
    return tuple(dot(row, x) for row in A)


def lin(x, V):
    # Sparse vector sum over Z. Works also on the 16-tuples below.
    assert len(x) == len(V)
    z = [0] * len(V[0])
    for a, v in zip(x, V):
        if a:
            for j, b in enumerate(v):
                z[j] += a * b
    return tuple(z)


def mm(A, B):
    return tuple(lin(row, B) for row in A)


p = 786433
assert all(p % i for i in range(2, isqrt(p) + 1))
z = next(
    x
    for x in (pow(t, (p - 1) // 48, p) for t in range(2, p))
    if pow(x, 48, p) == 1 and 1 not in (pow(x, 24, p), pow(x, 16, p))
)
rt = [pow(z, i, p) for i in range(48)]
units = [j for j in range(48) if gcd(j, 48) == 1]


def inv(x):
    return pow(x, -1, p)


def reduce_p(v):
    return tuple(x % p for x in v)


def diagmul(c, v):
    return tuple(c * b % p for b in v)


def solve(A, b):
    """Row reduction over the splitting field. The columns must be independent.
    Return None only when the augmented system is inconsistent.
    """
    H = [(*row, y) for row, y in zip(A, b)]
    n = len(A[0])
    for i in range(n):
        k = next(j for j in range(i, len(H)) if H[j][i] % p)
        H[i], H[k] = H[k], H[i]
        u = H[i] = diagmul(inv(H[i][i]), H[i])
        for j, row in enumerate(H):
            if j != i and row[i]:
                H[j] = tuple((a - row[i] * b) % p for a, b in zip(row, u))
    if any(row[-1] % p for row in H[n:]):
        return None
    return tuple(row[-1] for row in H[:n])


def rank_p(A):
    pivots = {}
    for row in A:
        v = reduce_p(row)
        for j in range(len(v)):
            a = v[j]
            if a:
                if j not in pivots:
                    pivots[j] = diagmul(inv(a), v)
                    break
                v = tuple((x - a * y) % p for x, y in zip(v, pivots[j]))
    return len(pivots)


class Poly(tuple):
    """The coefficients of a reduced polynomial, constant first."""

    def __add__(self, y):
        if y == 0:
            return self
        if isinstance(y, int):
            y = constant(y)
        return Poly(add(self, y))

    __radd__ = __add__

    def __neg__(self):
        return Poly(-a for a in self)

    def __sub__(self, y):
        return self + (-y)

    def __mul__(self, y):
        if isinstance(y, int):
            return Poly(y * a for a in self)
        return multiply(self, y)

    __rmul__ = __mul__

    @lru_cache(maxsize=8000)
    def sigma(self, k):
        return Poly(lin(self, tuple(root[j * k % 48] for j in range(16))))

    @lru_cache(maxsize=8000)
    def at(self, k=1):
        return sum(a * rt[i * k % 48] for i, a in enumerate(self)) % p

    def divide(self, m):
        assert not any(x % m for x in self)
        return Poly(x // m for x in self)


@cache
def constant(x):
    return Poly((x,) + (0,) * 15)


@lru_cache(maxsize=60000)
def multiply(x, y):
    v = [0] * 31
    for i, a in enumerate(x):
        if a:
            for j, b in enumerate(y):
                v[i + j] += a * b
    for k in range(30, 15, -1):
        v[k - 8] += v[k]
        v[k - 16] -= v[k]
    return Poly(v[:16])


O, U = constant(0), constant(1)
Z = Poly((0, 1) + (0,) * 14)
root = [U]
for _ in range(47):
    root.append(root[-1] * Z)
assert root[-1] * Z == U and root[24] == -U and root[1].at() == z
r, h = root[6] + root[-6], root[4] + root[-4]
assert r * r == 2 * U and h * h == 3 * U
D, x, y = (
    144 * U + 96 * r + 80 * h + 56 * r * h,
    3 * U + 2 * r + 2 * h + r * h,
    2 * U + r + h + r * h,
)
assert D == 4 * (U + x * x) == (6 * U + 2 * h) * (U + y * y)


def evaluate(E, den, k=1):
    q = inv(den.at(k))
    return tuple(tuple(t.at(k) * q % p for t in row) for row in E)


def verify_s(E, den):
    n = len(E)
    assert E == transpose(E)
    dual = tuple(E.index(tuple(a.sigma(-1) for a in row)) for row in E)
    assert len(set(dual)) == n
    square = den * den
    for i in range(n):
        for j in range(n):
            assert dot(E[i], E[j]) == (square if dual[i] == j else O)
    return dual


def fusion(E, den):
    """Find the proposed tensor at p, then check its exact diagonalization."""
    dual = verify_s(E, den)
    S = evaluate(E, den)
    assert all(S[0])
    inverse = tuple(tuple(a * inv(b) % p for a, b in zip(S[i], S[0])) for i in dual)
    # The right-hand sides use the small number of nonzero polynomial entries.
    columns = [
        tuple(tuple((k, a) for k, a in enumerate(v) if a) for v in row) for row in E
    ]
    N = []
    n = len(E)
    for i in range(n):
        row = []
        for j in range(n):
            if j < i:
                row.append(N[j][i])
                continue
            v = reduce_p(tuple(a * b for a, b in zip(S[i], S[j])))
            a = reduce_p(mv(inverse, v))
            for t in range(n):
                z0 = [0] * 16
                for m, coeff in zip(a, columns[t]):
                    if m:
                        for k, value in coeff:
                            z0[k] += m * value
                assert E[i][t] * E[j][t] == E[0][t] * Poly(z0)
            assert a[0] == int(j == dual[i])
            row.append(a)
        N.append(tuple(row))
    assert N[0] == eye(n)
    return tuple(N), dual


def read():
    data = json.loads(Path(__file__).with_name("quartic_moddata.json").read_text())
    values = [Poly(x) for x in data["values"]]
    assert all(len(v) == 16 for v in values)
    E = tuple(tuple(values[int(k, 36)] for k in row) for row in data["mask"])
    T = tuple(data["twists"])
    B = tuple(map(tuple, data["ising"]))
    assert len(B) == len(T) == len(E) == 40 and all(len(row) == 40 for row in E)
    H = []
    for a, b, s, x, u, v in B:
        w = (-s + x + u - v, -s + x - u + v, -s - x + u + v, s + x + u + v)
        assert all(k >= 0 and k % 2 == 0 for k in w)
        H.append((a, b, *(k // 2 for k in w)))
    return E, T, (B, tuple(H))


E, T, BRANCH = read()


@cache
def verify():
    N, dual = fusion(E, 48 * U)
    assert max(a for table in N for row in table for a in row) == 18
    assert all(T[j] == T[dual[j]] for j in range(40))
    R = [[root[T[k]] * u for k, u in enumerate(row)] for row in E]
    for i, j in product(range(40), repeat=2):
        assert dot(R[i], E[j]) == 48 * root[(-T[i] - T[j]) % 48] * E[i][j]
    keys = {tuple(s * x for x in row) for s in (1, -1) for row in E}
    for a in units:
        for row in E:
            assert tuple(x.sigma(a) for x in row) in keys
    # S and T in the example only serve as a comparison at this point.
    # Check the indicators needed to resolve the repeated rows.
    weights = [
        (E[0][i] * E[0][j]) * root[(2 * T[i] - 2 * T[j]) % 48]
        for i in range(40)
        for j in range(40)
    ]
    coeffs = transpose([v for row in N for v in row])
    indicators = tuple(Poly(lin(row, weights)).divide(48**2) for row in coeffs)
    assert all(v == (U if i == dual[i] else O) for i, v in enumerate(indicators))
    return N, dual
