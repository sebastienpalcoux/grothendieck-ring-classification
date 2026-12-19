"""Small triangular quotient algebras over Q.

Arguments specify monic relations for successive generators. Coefficients
are integers with a common positive denominator. A monomial is the tuple
of its exponents. No algebraic independence or irreducibility is needed:
a zero in a quotient stays zero on evaluation at the specified radicals.
"""

from functools import lru_cache
from math import gcd, lcm


def algebra(n):
    zero = (0,) * n
    relations = []

    def add(a, b):
        return tuple(x + y for x, y in zip(a, b))

    class Element:
        __slots__ = ("p", "d")

        def __init__(self, terms, d=1):
            if type(terms) is int:
                terms = {zero: terms}
            assert type(d) is int and d > 0
            g = gcd(d, *terms.values())
            self.d = d // g
            self.p = {m: v // g for m, v in terms.items() if v}

        def __eq__(self, rhs):
            if type(rhs) is int:
                rhs = Element(rhs)
            return self.d == rhs.d and self.p == rhs.p

        def __add__(self, rhs):
            if type(rhs) is int:
                rhs = Element(rhs)
            d = lcm(self.d, rhs.d)
            out = {m: x * (d // self.d) for m, x in self.p.items()}
            for m, v in rhs.p.items():
                out[m] = out.get(m, 0) + v * (d // rhs.d)
            return Element(out, d)

        __radd__ = __add__

        def __neg__(self):
            return Element({m: -v for m, v in self.p.items()}, self.d)

        def __sub__(self, rhs):
            return self + (-rhs)

        def __rsub__(self, lhs):
            return -self + lhs

        def __truediv__(self, k):
            assert type(k) is int and k > 0
            return Element(self.p, self.d * k)

        def __mul__(self, rhs):
            if type(rhs) is int:
                return Element({m: v * rhs for m, v in self.p.items()}, self.d)
            terms = {}
            for m, x in self.p.items():
                for t, y in rhs.p.items():
                    h = sum_exponents(m, t)
                    terms[h] = terms.get(h, 0) + x*y
            return normal(terms, self.d * rhs.d)

        __rmul__ = __mul__

        def __pow__(self, e):
            assert type(e) is int and e >= 0
            a = Element(1)
            for _ in range(e):
                a = a * self
            return a

        def bar(self):
            # The first generator is a root of unity. The remaining
            # generators are each either real or purely imaginary.
            terms = {}
            for m, x in self.p.items():
                j = (-m[0]) % period[0]
                if sum(k for k, (_, _, neg) in zip(m, relations) if neg) % 2:
                    x = -x
                terms[(j,) + m[1:]] = x
            return normal(terms, self.d)

    period = []
    sum_exponents = lru_cache(None)(add)

    @lru_cache(None)
    def reduce_monomial(m):
        # Reduce last variable first. Its defining relation involves
        # only earlier variables and strictly smaller powers of itself.
        for j in reversed(range(len(relations))):
            k, rhs, _ = relations[j]
            if m[j] >= k:
                t = m[:j] + (m[j] - k,) + m[j+1:]
                return normal({add(t, e): v for e, v in rhs.p.items()}, rhs.d)
        return Element({m: 1})

    def normal(terms, d):
        a = [(reduce_monomial(m), v) for m, v in terms.items() if v]
        scale = lcm(*(x.d for x, v in a))
        out = {}
        for x, v in a:
            c = v * (scale // x.d)
            for m, y in x.p.items():
                out[m] = out.get(m, 0) + c*y
        return Element(out, d * scale)

    def gen():
        j = len(relations)
        assert j < n
        return Element({zero[:j] + (1,) + zero[j+1:]: 1})

    def cyclotomic(m):
        assert not relations and m in (5, 7, 32)
        w = gen()
        period.append(m)
        if m in (5, 7):
            relations.append((m-1, -sum(w**j for j in range(m-1)), False))
        else:
            relations.append((16, Element(-1), False))
        assert w**m == 1
        return w

    def radical(sq, imaginary=False):
        if type(sq) is int:
            sq = Element(sq)
        t = gen()
        relations.append((2, sq, imaginary))
        assert t*t == sq
        return t

    return cyclotomic, radical
