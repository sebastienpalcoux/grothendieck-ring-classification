"""Trivalent maps in SU(2)_10 times SU(2)_2, with the second
braiding changed by a sign on two odd inputs. All arithmetic exact.
"""

from functools import cache
from itertools import product
from math import prod

from quartic_radicals import C15, ONE, TWO, ZERO, radical, roots

U, J = (0, 0), (10, 2)


@cache
def interval(k, a, b):
    return tuple(range(abs(a - b), min(a + b, 2 * k - a - b) + 1, 2))


@cache
def outputs(a, b):
    return tuple(product(interval(10, a[0], b[0]), interval(2, a[1], b[1])))


@cache
def qint(k, n):
    if n < 2:
        return (ZERO, ONE)[n]
    return (2 * C15 if k == 10 else TWO) * qint(k, n - 1) - qint(k, n - 2)


@cache
def factorial(k, n):
    assert n >= 0
    return prod((qint(k, m) for m in range(1, n + 1)), start=ONE)


@cache
def racah(k, a, b, c, t, e, f):
    def triangle(x, y, z):
        h = (x + y + z) // 2
        return prod(factorial(k, h - l) for l in (x, y, z)) / factorial(k, h + 1)

    A = ((a + b + e) // 2, (c + t + e) // 2, (a + t + f) // 2, (b + c + f) // 2)
    B = ((a + b + c + t) // 2, (a + c + e + f) // 2, (b + t + e + f) // 2)
    value = ZERO
    for j in range(max(A), min(B) + 1):
        den = prod(factorial(k, j - h) for h in A) * prod(
            factorial(k, h - j) for h in B
        )
        value += (-1) ** (j + B[0]) * factorial(k, j + 1) / den
    if not value:
        return ZERO
    d = qint(k, e + 1) * qint(k, f + 1)
    d *= triangle(a, b, e) * triangle(c, t, e) * triangle(a, t, f) * triangle(b, c, f)
    return value * radical(d)


@cache
def F(a, b, c, t, e, f):
    assert e in outputs(a, b) and t in outputs(e, c)
    assert f in outputs(b, c) and t in outputs(a, f)
    p, q = zip(a, b, c, t, e, f)
    return racah(10, *p) * racah(2, *q)


def exponent(k, i, j, l):
    return 48 * ((i + j - l) // 2) + (12 // (k + 2)) * (
        l * (l + 2) - i * (i + 2) - j * (j + 2)
    )


def check_gauge(k):
    """Single-factor hexagon after division by the right-hand braiding phase.
    All phase *ratios* use zeta_48. The F matrices are real and R is
    symmetric in the two inputs, so conjugation gives the other hexagon.
    """
    for a, b, c in product(range(k + 1), repeat=3):
        for e in interval(k, a, b):
            for t in interval(k, e, c):
                for g in interval(k, a, c):
                    if t not in interval(k, b, g):
                        continue
                    e0 = exponent(k, a, b, e) + exponent(k, a, c, g)
                    lhs = ZERO
                    for f in interval(k, b, c):
                        if t in interval(k, a, f):
                            j = exponent(k, a, f, t) - e0
                            assert j % 2 == 0
                            lhs += (
                                roots[(j // 2) % 48]
                                * racah(k, a, b, c, t, e, f)
                                * racah(k, b, c, a, t, f, g)
                            )
                    assert lhs == racah(k, b, a, c, t, e, g)


@cache
def R(a, b, t):
    assert t in outputs(a, b)
    u = exponent(10, a[0], b[0], t[0]) + exponent(2, a[1], b[1], t[1])
    assert u % 2 == 0
    return roots[(u // 2 + 24 * a[1] * b[1]) % 48]


# Objects are leaves, ordered direct sums, or binary products.
def direct(*terms):
    return ("+", *terms)


def tensor(a, b):
    return ("*", a, b)


@cache
def paths(x):
    """Basis paths into x, indexed by simple output."""
    if isinstance(x[0], int):
        return {x: ((),)}
    d = {}
    if x[0] == "+":
        for i, a in enumerate(x[1:]):
            for t, q in paths(a).items():
                d.setdefault(t, []).extend((i, j) for j in range(len(q)))
    else:
        _, a, b = x
        for s, v in paths(a).items():
            for r, w in paths(b).items():
                for t in outputs(s, r):
                    d.setdefault(t, []).extend(
                        (s, i, r, j) for i in range(len(v)) for j in range(len(w))
                    )
    return {t: tuple(v) for t, v in d.items()}


@cache
def places(x):
    return {t: {v: i for i, v in enumerate(q)} for t, q in paths(x).items()}


class Map:
    """An entry (t,i,j,v) maps source path i to v times target path j at t."""

    def __init__(self, x, y, terms):
        self.x, self.y = x, y
        d = {}
        for t, i, j, v in terms:
            if v:
                a = (t, i, j)
                d[a] = d.get(a, ZERO) + v
        self.d = {a: v for a, v in d.items() if v}

    def __iter__(self):
        return ((*a, v) for a, v in self.d.items())

    def __eq__(self, g):
        return self.x == g.x and self.y == g.y and self.d == g.d

    def adjoint(self):
        return Map(self.y, self.x, ((t, j, i, v.conj()) for t, i, j, v in self))

    def scale(self, c):
        return Map(self.x, self.y, ((t, i, j, c * v) for t, i, j, v in self))

    def __add__(self, g):
        assert self.x == g.x and self.y == g.y
        return Map(self.x, self.y, (*self, *g))

    def __matmul__(self, g):
        assert self.x == g.y
        entries = {}
        for t, k, j, v in self:
            entries.setdefault((t, k), []).append((j, v))
        return Map(
            g.x,
            self.y,
            ((t, i, j, v * w) for t, i, k, w in g for j, v in entries.get((t, k), ())),
        )

    def times(self, g):
        x, y = tensor(self.x, g.x), tensor(self.y, g.y)
        a, b = places(x), places(y)
        return Map(
            x,
            y,
            (
                (t, a[t][s, i, r, k], b[t][s, j, r, l], v * w)
                for s, i, j, v in self
                for r, k, l, w in g
                for t in outputs(s, r)
            ),
        )

    def then(self, g):
        if self.y == g.x:
            return g @ self
        return g @ change(self.y, g.x) @ self


@cache
def identity(x):
    return Map(
        x, x, ((t, i, i, ONE) for t, v in paths(x).items() for i in range(len(v)))
    )


@cache
def inclusion(x, n):
    z = x[n + 1]
    return Map(
        z,
        x,
        (
            (t, j, places(x)[t][n, j], ONE)
            for t, v in paths(z).items()
            for j in range(len(v))
        ),
    )


@cache
def assoc(a, b, c):
    x, y = tensor(tensor(a, b), c), tensor(a, tensor(b, c))

    def entries():
        for t, p in paths(x).items():
            for n, (e, l, w, k) in enumerate(p):
                u, i, v, j = paths(tensor(a, b))[e][l]
                for f in outputs(v, w):
                    if t in outputs(u, f):
                        m = places(tensor(b, c))[f][v, j, w, k]
                        yield t, n, places(y)[t][u, i, f, m], F(u, v, w, t, e, f)

    return Map(x, y, entries())


@cache
def braid(a, b):
    x, y = tensor(a, b), tensor(b, a)
    return Map(
        x,
        y,
        (
            (t, n, places(y)[t][v, j, u, i], R(u, v, t))
            for t, p in paths(x).items()
            for n, (u, i, v, j) in enumerate(p)
        ),
    )


@cache
def unitor(a, left):
    x = tensor(U, a) if left else tensor(a, U)
    return Map(
        x,
        a,
        (
            (t, n, j if left else i, ONE)
            for t, p in paths(x).items()
            for n, (_, i, _, j) in enumerate(p)
        ),
    )


@cache
def normalize(x):
    """Right-associated form. Direct sums are treated as leaves."""
    if x[0] != "*":
        return identity(x)
    _, a, b = x
    p, q = normalize(a), normalize(b)
    u, v, f = p.y, q.y, p.times(q)
    if u == U:
        return unitor(v, True) @ f
    if v == U:
        return unitor(u, False) @ f
    if u[0] != "*":
        return f
    _, l, r = u
    return identity(l).times(normalize(tensor(r, v))) @ assoc(l, r, v) @ f


@cache
def change(x, y):
    if x == y:
        return identity(x)
    p, q = normalize(x), normalize(y)
    assert p.y == q.y
    return q.adjoint() @ p


class Free:
    """Matrices of maps between free modules, represented by Lx -> y."""

    def __init__(self, L, delta):
        self.L = L
        self.delta = delta
        self.eps = inclusion(L, 0).adjoint()

    def lift(self, f):
        return f @ unitor(f.x, True) @ self.eps.times(identity(f.x))

    def compose(self, f, g):
        _, L, x = g.x
        assert L == self.L and f.x == tensor(L, g.y)
        return f @ identity(L).times(g) @ assoc(L, L, x) @ self.delta.times(identity(x))

    def first(self, f, v):
        x = f.x[2]
        return f.times(identity(v)) @ assoc(self.L, x, v).adjoint()

    def second(self, u, g):
        y = g.x[2]
        a = assoc(self.L, u, y).adjoint()
        b = braid(u, self.L).adjoint().times(identity(y))
        return identity(u).times(g) @ assoc(u, self.L, y) @ b @ a
