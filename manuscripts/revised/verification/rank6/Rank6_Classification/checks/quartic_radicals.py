"""Exact arithmetic for the two Morita constructions.

The base coordinates are in 1, sqrt(2), sqrt(3), sqrt(6). A key in
0..31 selects a product of the five roots of GENERATORS, the last
one i. All dictionary entries use a common positive denominator.
"""

from fractions import Fraction
from functools import cache, lru_cache
from math import gcd, isqrt, lcm

BASE = (1, 0, 0, 0)
GENERATORS = ((0, 1, 0, 0), (0, 0, 1, 0), (1, 1, 0, 0), (1, 0, 1, 0), (-1, 0, 0, 0))


def mul(x, y):
    a, b, c, d = x
    e, f, g, h = y
    return (
        a * e + 2 * b * f + 3 * c * g + 6 * d * h,
        a * f + b * e + 3 * c * h + 3 * d * g,
        a * g + c * e + 2 * b * h + 2 * d * f,
        a * h + d * e + b * g + c * f,
    )


def scale(v, k):
    return tuple(t * k for t in v)


def add(x, y):
    return tuple(a + b for a, b in zip(x, y))


SQUARES = [BASE]
for t in GENERATORS:
    SQUARES.extend([mul(t, v) for v in SQUARES])


class Number:
    """Immutable exact coefficient. A zero vector has no dictionary keys."""

    __slots__ = ("data", "d")

    def __init__(self, data, d=1):
        self.data = {k: v for k, v in data.items() if any(v)}
        if d != 1:
            g = gcd(d, *(a for v in self.data.values() for a in v))
            if d < 0:
                g = -g
            if g != 1:
                self.data = {k: tuple(a // g for a in v) for k, v in self.data.items()}
                d //= g
        self.d = d

    def __bool__(self):
        return bool(self.data)

    def __eq__(self, y):
        if isinstance(y, int):
            y = integer(y)
        return self.d == y.d and self.data == y.data

    def __hash__(self):
        return hash((self.d, frozenset(self.data.items())))

    def __add__(self, y):
        if isinstance(y, int):
            y = integer(y)
        if not y:
            return self
        if not self:
            return y
        g = gcd(self.d, y.d)
        data = {k: scale(v, y.d // g) for k, v in self.data.items()}
        for k, v in y.data.items():
            t = scale(v, self.d // g)
            data[k] = add(data[k], t) if k in data else t
        return Number(data, self.d * y.d // g)

    __radd__ = __add__

    def __neg__(self):
        return Number({k: scale(v, -1) for k, v in self.data.items()}, self.d)

    def __sub__(self, y):
        return self + (-y)

    def __mul__(self, y):
        if isinstance(y, int):
            y = integer(y)
        if not self or not y:
            return ZERO
        if self is ONE or self == ONE:
            return y
        if y is ONE or y == ONE:
            return self
        return product(self, y)

    __rmul__ = __mul__

    def conj(self):
        return Number(
            {k: (scale(v, -1) if k & 16 else v) for k, v in self.data.items()}, self.d
        )

    def inverse(self):
        """Only base-field denominators occur in the Racah formula."""
        ((k, (a, b, c, d)),) = self.data.items()
        assert k == 0
        z = (a, -b, c, -d)
        u = mul((a, b, c, d), z)
        v = mul(z, (u[0], 0, -u[2], 0))
        t = mul((a, b, c, d), v)
        assert t[0] and not any(t[1:])
        return Number({0: scale(v, self.d)}, t[0])

    def __truediv__(self, y):
        if isinstance(y, int):
            y = integer(y)
        return self * y.inverse()

    def __repr__(self):
        return f"{self.data}/{self.d}"


@lru_cache(maxsize=30000)
def product(x, y):
    data = {}
    for j, v in x.data.items():
        for k, w in y.data.items():
            z = mul(v, w)
            if j & k:
                z = mul(z, SQUARES[j & k])
            a = j ^ k
            data[a] = add(data[a], z) if a in data else z
    return Number(data, x.d * y.d)


@cache
def integer(n):
    return Number({0: (n, 0, 0, 0)})


ZERO, ONE = integer(0), integer(1)
TWO, THREE = (Number({0: v}) for v in GENERATORS[:2])
I = Number({16: BASE})


def sign(x, level):
    """Compare a+b*sqrt(d) with zero by comparing squares if signs differ."""
    if not level:
        return (x[0] > 0) - (x[0] < 0)
    d, h = level + 1, 1 << (level - 1)
    a = x[:h] + (0,) * (4 - h)
    b = x[h : 2 * h] + (0,) * (4 - h)
    s, t = sign(a, level - 1), sign(b, level - 1)
    if not s or not t or s == t:
        return s or t
    return s * sign(add(mul(a, a), scale(mul(b, b), -d)), level - 1)


@cache
def root_at_level(x, level):
    if sign(x, level) < 0:
        return None
    if not level:
        z = Fraction(x[0])
        w = Fraction(isqrt(z.numerator), isqrt(z.denominator))
        return (w, 0, 0, 0) if w * w == z else None
    d, h = level + 1, 1 << (level - 1)
    a = x[:h] + (0,) * (4 - h)
    b = x[h : 2 * h] + (0,) * (4 - h)
    if not any(b):
        w = root_at_level(a, level - 1)
        if w is not None:
            return w
        w = root_at_level(scale(a, Fraction(1, d)), level - 1)
        return None if w is None else (0,) * h + w[:h] + (0,) * (4 - 2 * h)
    n = root_at_level(add(mul(a, a), scale(mul(b, b), -d)), level - 1)
    if n is None:
        return None
    for t in (1, -1):
        u = root_at_level(scale(add(a, scale(n, t)), Fraction(1, 2)), level - 1)
        if u is None or not any(u):
            continue
        if level == 1:
            v = (b[0] / (2 * u[0]),)
        else:
            v = scale(
                mul(b, (u[0], -u[1], 0, 0)),
                Fraction(1, 2) / (u[0] * u[0] - 2 * u[1] * u[1]),
            )
        w = u[:h] + v[:h] + (0,) * (4 - 2 * h)
        assert mul(w, w) == x
        return scale(w, sign(w, level))


@cache
def radical(x):
    """Return the positive square root with a checked factorization."""
    if not x:
        return ZERO
    for mask in range(16):
        y = x / Number({0: SQUARES[mask]})
        ((key, v),) = y.data.items()
        assert key == 0
        w = root_at_level(tuple(Fraction(t, y.d) for t in v), 2)
        if w is not None:
            d = lcm(*(a.denominator for a in w))
            assert all((a * d).denominator == 1 for a in w)
            r = Number({mask: tuple(int(a * d) for a in w)}, d)
            assert r * r == x and sign(w, 2) > 0
            return r
    raise ValueError(f"Unexpected square class of {x}")


C15 = (TWO * THREE + TWO) / 4
ZETA = radical((ONE + C15) / 2) + I * radical((ONE - C15) / 2)
roots = [ONE]
for _ in range(47):
    roots.append(roots[-1] * ZETA)
assert roots[-1] * ZETA == ONE and roots[12] == I and roots[24] == -ONE
