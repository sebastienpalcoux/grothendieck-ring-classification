"""Replay both coefficient pentagons of the R'(4) construction.

Read the actual printed arithmetic data from fourcoeff.tex.  The carrier
category is Ising (SU(2) at level 2) times the positive semion.  We use
the inverse of the oppositely ordered braiding for the central lifts.
Only the standard library is required.  Run with python3 -B -E -S.
"""

from functools import cache, lru_cache
from itertools import product
from math import gcd
from pathlib import Path

if not __debug__:
    raise RuntimeError("Run without -O")


# Field operations. All intermediate scalar entries happen to be homogeneous.
# An entry (tag, den, a) means z^(tag mod 2) r^(tag div 2) a(w) / den,
# where z=exp(pi*i/24), w=z^2 and r=4 sqrt((-2+2 sqrt2-sqrt3+sqrt6)/24).
def element(tag, den, a):
    assert den > 0
    if not any(a):
        return (0, 1, (0,) * 8)
    g = gcd(den, *a)
    return tag, den // g, tuple(t // g for t in a)


def reduce_poly(p):
    # w^8=w^4-1
    for j in range(len(p) - 1, 7, -1):
        p[j - 4] += p[j]
        p[j - 8] -= p[j]
    return tuple(p[:8])


ZERO = element(0, 1, [0] * 8)
ONE = element(0, 1, [1] + [0] * 7)


def plus(u, v):
    if u == ZERO:
        return v
    if v == ZERO:
        return u
    tag, d, x = u
    t, e, y = v
    assert tag == t
    return element(tag, d * e, tuple(e * a + d * b for a, b in zip(x, y)))


def scale(u, num, den=1):
    return element(u[0], u[1] * den, [num * a for a in u[2]])


def convolution(x, y, shift=0):
    p = [0] * (15 + shift)
    for i, v in enumerate(x, shift):
        if v:
            for j, w in enumerate(y):
                p[i + j] += v * w
    return reduce_poly(p)


R2 = (-4, 6, -4, 6, 0, -2, 2, -4)  # 3r^2


@lru_cache(maxsize=50000)
def times(u, v):
    if u == ONE:
        return v
    if v == ONE:
        return u
    tag, d, x = u
    t, e, y = v
    out = convolution(x, y, tag & t & 1)
    if tag & t & 2:
        out = convolution(out, R2)
        d *= 3
    return element(tag ^ t, d * e, out)


@cache
def conjugate(u):
    tag, d, x = u
    p = [0] * 24
    for j, a in enumerate(x):
        p[(-j - (tag & 1)) % 24] = a
    return element(tag, d, reduce_poly(p))


@cache
def phase(n):
    p = [0] * 24
    p[(n // 2) % 24] = 1
    return element(n % 2, 1, reduce_poly(p))


def root(n):
    """Sixteenth roots for the braiding."""
    return phase(3 * n)


def cosine2(n):
    return plus(phase(n), phase(-n))


SQRT2 = cosine2(6)
SQRT3 = cosine2(4)
INVSQRT2 = scale(SQRT2, 1, 2)
assert times(INVSQRT2, SQRT2) == ONE
assert times(SQRT3, SQRT3) == scale(ONE, 3)
assert element(0, 1, R2) == scale(
    plus(
        plus(scale(ONE, -2), scale(SQRT2, 2)),
        plus(scale(SQRT3, -1), times(SQRT2, SQRT3)),
    ),
    2,
)
assert all(times(phase(n), conjugate(phase(n))) == ONE for n in range(48))


def decode(word):
    if word == "." * 9:
        return ZERO
    assert len(word) == 9 and word[0] in "ABCD"
    digits = ".ABCDEFGHIJKLMNOPQR"

    def value(c):
        return digits.index(c.upper()) * (-1 if c.islower() else 1)

    return element("ABCD".index(word[0]), 6, [value(c) for c in word[1:]])


# Block matrices indexed by simple labels. All indices start at zero.


def add_entry(entries, pos, value):
    new = plus(entries.get(pos, ZERO), value)
    if new == ZERO:
        entries.pop(pos, None)
    else:
        entries[pos] = new


class Sparse:
    def __init__(self, entries):
        self.entries = entries
        self.nnz = len(entries)

    def __matmul__(self, other):
        rows = {}
        for (k, j), v in other.entries.items():
            rows.setdefault(k, []).append((j, v))
        out = {}
        for (i, k), u in self.entries.items():
            for j, v in rows.get(k, ()):
                add_entry(out, (i, j), times(u, v))
        return Sparse(out)

    def __add__(self, other):
        out = dict(self.entries)
        for k, v in other.entries.items():
            add_entry(out, k, v)
        return Sparse(out)

    def adjoint(self):
        return Sparse({(j, i): conjugate(v) for (i, j), v in self.entries.items()})


# Skeletal trees and linear maps in the coefficient category.
Z = (0, 0)


@cache
def objf(a, b):
    return tuple(
        (t, a[1] ^ b[1])
        for t in range(abs(a[0] - b[0]), min(a[0] + b[0], 4 - a[0] - b[0]) + 1, 2)
    )


@cache
def Fs(a, b, c, d, e, f):
    labels = (a[0], b[0], c[0])
    semion_sign = a[1] * b[1] * c[1]
    if labels == (1, 1, 1) and d[0] == 1:
        return times(root(8 * (semion_sign + (e[0] == 0 and f[0] == 0))), INVSQRT2)
    negative = (sorted(labels) == [1, 1, 2] and d[0] == 2) or (
        sorted(labels) == [1, 2, 2] and d[0] == 1
    )
    return root(8 * (semion_sign + negative))


@cache
def RR(a, b, c):
    i, j, k = a[0], b[0], c[0]
    cas = lambda n: n * (n + 2)
    return root(
        8 * ((i + j - k) // 2) + (cas(k) - cas(i) - cas(j)) // 2 + 4 * a[1] * b[1]
    )


def S(*x):
    return ("s", *x)


def T(x, y):
    return ("t", x, y)


def atom(o):
    return isinstance(o[0], int)


@cache
def bas(o):
    if atom(o):
        return {o: (0,)}
    d = {}
    if o[0] == "s":
        for i, a in enumerate(o[1:]):
            for k, v in bas(a).items():
                d.setdefault(k, []).extend((i, j) for j in range(len(v)))
    else:
        _, a, b = o
        for i, u in bas(a).items():
            for j, v in bas(b).items():
                for k in objf(i, j):
                    d.setdefault(k, []).extend(
                        (i, x, j, y) for x, y in product(range(len(u)), range(len(v)))
                    )
    return {k: tuple(v) for k, v in d.items()}


@cache
def pos(o):
    return {k: {i: j for j, i in enumerate(v)} for k, v in bas(o).items()}


class M:
    def __init__(self, x, y, m):
        self.x = x
        self.y = y
        self.m = m

    def __matmul__(self, f):
        assert self.x == f.y, (self.x, f.y)
        return M(f.x, self.y, {k: a @ f.m[k] for k, a in self.m.items() if k in f.m})

    def adj(self):
        return M(self.y, self.x, {k: v.adjoint() for k, v in self.m.items()})


def mat(x, y, gen):
    out = {}
    for k, col, row, v in gen:
        if v == 1:
            v = ONE
        if v != ZERO:
            add_entry(out.setdefault(k, {}), (row, col), v)
    return M(x, y, {k: Sparse(d) for k, d in out.items() if d})


@cache
def Id(x):
    return M(
        x,
        x,
        {k: Sparse({(i, i): ONE for i in range(len(v))}) for k, v in bas(x).items()},
    )


def terms(f):
    for k, m in f.m.items():
        for (t, s), v in m.entries.items():
            yield k, s, t, v


def ten(f, g):
    x, y = T(f.x, g.x), T(f.y, g.y)
    X, Y = pos(x), pos(y)
    z = list(terms(g))

    def gen():
        for a, s, t, v in terms(f):
            for b, h, l, w in z:
                for k in objf(a, b):
                    yield k, X[k][(a, s, b, h)], Y[k][(a, t, b, l)], times(v, w)

    return mat(x, y, gen())


@cache
def assoc(a, b, c):
    x, y = T(T(a, b), c), T(a, T(b, c))
    Y = pos(y)

    def gen():
        for t, V in bas(x).items():
            for n, (p, z, k, h) in enumerate(V):
                i, l, j, m = bas(T(a, b))[p][z]
                for q in objf(j, k):
                    if t in objf(i, q):
                        F = Fs(i, j, k, t, p, q)
                        if F != ZERO:
                            v = pos(T(b, c))[q][(j, m, k, h)]
                            yield t, n, Y[t][(i, l, q, v)], F

    return mat(x, y, gen())


@cache
def braid(a, b):
    x, y = T(a, b), T(b, a)
    return mat(
        x,
        y,
        (
            (k, s, pos(y)[k][(j, v, i, u)], RR(i, j, k))
            for k, V in bas(x).items()
            for s, (i, u, j, v) in enumerate(V)
        ),
    )


@cache
def embed(Sum, i):
    a = Sum[i + 1]
    return mat(
        a,
        Sum,
        (
            (k, j, pos(Sum)[k][(i, j)], 1)
            for k, V in bas(a).items()
            for j in range(len(V))
        ),
    )


def stack(x, y, fs):
    d = {}
    for k in bas(y).keys() & bas(x).keys():
        q = [f.m[k] for f in fs if k in f.m]
        if q:
            d[k] = sum(q[1:], q[0])
    return M(x, y, d)


# Check the coefficient category independently on simple objects.
def agree(f, g):
    assert f.x == g.x and f.y == g.y
    for label in f.m.keys() | g.m.keys():
        lhs = f.m[label].entries if label in f.m else {}
        rhs = g.m[label].entries if label in g.m else {}
        assert lhs == rhs


def verify_base():
    simples = tuple(product(range(3), range(2)))
    for a, b, c in product(simples, repeat=3):
        abc = assoc(a, b, c)
        agree(abc.adj() @ abc, Id(T(T(a, b), c)))
        left = (
            assoc(b, c, a).adj()
            @ ten(Id(b), braid(a, c))
            @ assoc(b, a, c)
            @ ten(braid(a, b), Id(c))
            @ abc.adj()
        )
        right = (
            assoc(c, a, b)
            @ ten(braid(a, c), Id(b))
            @ assoc(a, c, b).adj()
            @ ten(Id(a), braid(b, c))
            @ abc
        )
        agree(braid(a, T(b, c)), left)
        agree(braid(T(a, b), c), right)
    for a, b, c, d in product(simples, repeat=4):
        lhs = (
            ten(Id(a), assoc(b, c, d))
            @ assoc(a, T(b, c), d)
            @ ten(assoc(a, b, c), Id(d))
        )
        rhs = assoc(a, b, T(c, d)) @ assoc(T(a, b), c, d)
        agree(lhs, rhs)
    print(
        "Verified all 1296 coefficient-category pentagons and both hexagons on all triples."
    )


# A coefficient summand is H_{ij}^k, in the notation of the paper.
G = (0, 1)
SIG = (1, 0)
B = S(SIG, SIG, (1, 1), (1, 1))
bits = (0, 1)


def H(i, j, k):
    if i == j == 1:
        return (G, B)[k]
    return Z if i + j == k else None


def triple(i, j, k, t):
    left = [s for s in bits if H(i, j, s) and H(s, k, t)]
    right = [s for s in bits if H(j, k, s) and H(i, s, t)]
    L = S(*(T(H(i, j, s), H(s, k, t)) for s in left))
    R = S(*(T(H(j, k, s), H(i, s, t)) for s in right))
    return (left, L), (right, R)


def explicit_maps():
    source = (Path(__file__).resolve().parents[1] / "fourcoeff.tex").read_text()
    data = source.split(r"\begin{verbatim}")[1].split(r"\end{verbatim}")[0]
    blocks = [
        list(map(str.split, block.splitlines())) for block in data.strip().split("\n\n")
    ]
    sizes = [2, 2, 8, 9, 8, 8]
    assert [len(b) for b in blocks] == sizes
    assert all(len(row) == len(b) for b in blocks for row in b)
    assert sum(s * s for s in sizes) == 281
    corner = times(root(-2), plus(scale(ONE, -3), scale(SQRT2, 2)))
    assert decode(blocks[3][0][0]) == corner
    result = []
    for t in bits:
        (_, L), (_, R) = triple(1, 1, 1, t)
        assert L == R
        entries = []
        for label, choices in sorted(bas(L).items()):
            table = blocks.pop(0)
            assert len(table) == len(choices)
            for row, line in enumerate(table):
                for col, w in enumerate(line):
                    entries.append((label, col, row, decode(w)))
        f = mat(L, R, entries)
        agree(f.adj() @ f, Id(L))
        result.append(f)
    assert not blocks
    print(
        "All six matrices in fourcoeff.tex are unitary. The rigidity corner is exact."
    )
    return result


@cache
def block(i, j, k, t, old, new):
    """Old intermediate output s, new output u on reassociation."""
    (left, L), (right, R) = triple(i, j, k, t)
    if i * j * k:
        return embed(R, right.index(new)).adj() @ ALPHA[t] @ embed(L, left.index(old))
    assert left == [old] and right == [new]
    # When one input is neutral, the two tensor products are identified
    # by strict unitors. Each contains at most one nontrivial coefficient.
    x, y = L[1], R[1]
    assert {k: len(v) for k, v in bas(x).items()} == {
        k: len(v) for k, v in bas(y).items()
    }
    return mat(x, y, ((k, r, r, ONE) for k, v in bas(x).items() for r in range(len(v))))


def verify_pentagon(t):
    """All objects use left bracketing for their three successive coefficients."""
    pairs = [(s, u) for s, u in product(bits, repeat=2) if H(s, 1, u) and H(u, 1, t)]
    middle = [(s, u) for s, u in product(bits, repeat=2) if H(s, u, t)]
    chains = [(H(1, 1, s), H(s, 1, u), H(u, 1, t)) for s, u in pairs]
    forks = [(H(1, 1, s), H(1, 1, u), H(s, u, t)) for s, u in middle]
    C = S(*(T(T(a, b), c) for a, b, c in chains))
    J = S(*(T(T(a, b), c) for a, b, c in forks))
    assert bas(C).keys() == bas(J).keys()
    A = []
    Q = []
    D = []
    E = []
    swap = []
    for i, (s, u) in enumerate(pairs):
        a, b, c = chains[i]
        src = embed(C, i).adj()
        for j, (v, w) in enumerate(pairs):
            dst = embed(C, j)
            if u == w:  # First two, alpha(111)
                A.append(dst @ ten(block(1, 1, 1, u, s, v), Id(c)) @ src)
            if s == v:  # Last two, alpha(1s1)
                Q.append(
                    dst
                    @ assoc(*chains[j]).adj()
                    @ ten(Id(a), block(1, s, 1, t, u, w))
                    @ assoc(a, b, c)
                    @ src
                )
        for j, (v, w) in enumerate(middle):
            if s != v:
                continue
            dst = embed(J, j)
            # Last two, alpha(s11) and alpha(11s), respectively
            D.append(
                dst
                @ assoc(*forks[j]).adj()
                @ ten(Id(a), block(s, 1, 1, t, u, w))
                @ assoc(a, b, c)
                @ src
            )
            E.append(
                src.adj()
                @ assoc(a, b, c).adj()
                @ ten(Id(a), block(1, 1, s, t, w, u))
                @ assoc(*forks[j])
                @ dst.adj()
            )
    for j, (s, u) in enumerate(middle):
        a, b, c = forks[j]
        swap.append(
            embed(J, middle.index((u, s)))
            @ ten(braid(b, a).adj(), Id(c))
            @ embed(J, j).adj()
        )
    f = stack(C, C, A)
    q = stack(C, C, Q)
    short = stack(J, C, E) @ stack(J, J, swap) @ stack(C, J, D)
    agree(f @ q @ f, short)
    dimensions = {a: len(v) for a, v in sorted(bas(C).items())}
    print("Output", t, ": pentagon verified in sizes", dimensions)
    return list(dimensions.values())


if __name__ == "__main__":
    verify_base()
    ALPHA = explicit_maps()
    assert verify_pentagon(0) == [9, 8, 8, 8]
    assert verify_pentagon(1) == [68, 68]
