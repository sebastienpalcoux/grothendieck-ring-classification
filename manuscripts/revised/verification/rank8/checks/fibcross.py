"""Opposite large ratios in the Fibonacci problem.

This is a rational certificate verifier. A vector of 21 coefficients
denotes a form in X,H,Y,Z,O (four positions each) and the constant.
The asserted inequalities all have form <= 0. Nonnegative combinations
of them suffice. The last routines check that the combinations cover
all allowed algebraic integers, reconstructed from quartic units.
No linear programming library is used in verification.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import chain
from math import isqrt
from pathlib import Path
import json
from quartic_field import Field, ONE, minus, scale, conjugate, rays


def coord(i):
    return tuple(int(j == i) for j in range(21))


def lin(*args):
    v = [0]*21
    for a, x in args:
        if a:
            for i, t in enumerate(x):
                if t:
                    v[i] += a*t
    return tuple(v)


def total(rows):
    return tuple(map(sum, zip(*rows)))


def diff(x, y):
    return tuple(a-b for a, b in zip(x, y))


X, H, Y, Z, O = (tuple(coord(4*i+j) for j in range(4)) for i in range(5))
I = coord(20)
# Error < 10^-15 for each of a, b and r.
G = 10**15
u = Q(isqrt(5*G*G), G)
a = (5-u)/10
b = 1-a
r = b-a
TOL = Q(1, 10**10)
GRID = 10**7
FLOOR = 10**12
CONDUCTORS = [8, 12, 13, 15, 20]


def field(c):
    assert c in CONDUCTORS
    return Field((5, c, c if c in (15, 20) else 5*c))


class Bounds:
    """All basic inequalities and the families of supporting planes.

    A square constraint is a list of (weight, form), and an upper
    bound (itself a form). A support uses a list of rational numbers l
    and replaces every f^2 by its lower bound 2*l*f-l^2.
    """
    def __init__(self, mode, d):
        self.mode, self.d = mode, d
        assert mode in (0, 1)
        c, h = (a, b) if not mode else (b, a)
        sign = 1-2*mode
        self.A, self.E, self.squares, self.cauchy = [], [], [], []
        A, E = self.A, self.E

        def le(x, k=0):
            A.append(lin((1, x), (-k, I)))

        def eq(x, k=0):
            E.append(lin((1, x), (-k, I)))

        def unit(x, k):
            le(x, k)
            le(lin((-1, x)))

        for rows in (X, H, O):
            for z in rows:
                unit(z, 1)
            le(rows[0], Q(1, 10**12))
        for rows in (Y, Z):
            for i, z in enumerate(rows):
                k = 2 if i else Q(1, 10**6)
                le(z, k)
                le(lin((-1, z)), k)

        for j, q, p in [(0, c, h), (2, h, c)]:
            x = X[j:j+2]+H[2-j:4-j]
            y = Y[j:j+2]+Z[2-j:4-j]
            eq(total(x), q)
            eq(total(y), p)
            self.cauchy.append((x, y, 4*p*p/q))

        def delta(W):
            return lin((1, W[2]), (1, W[3]), (-1, W[0]), (-1, W[1]))
        dn, dy = lin((sign, delta(X))), lin((-sign, delta(Y)))
        do = delta(O)
        for f in (dn, dy, do):
            unit(f, r)
        le(total(O[:2]), a)
        le(total(O[2:]), b)
        s, t, q = total(O), total(X), total(Y)
        le(q, 1)
        for e in (1, -1):
            le(lin((2*e, t), (-1, q)), e)
        self.squares.append(([(6, s)], lin((6, s), (-2, I), (1, t), (1, q))))
        # 4S+V, and the odd two-layer bound, at five.
        l = lin((2, dn), (-1, dy))
        rr = lin((r, I))
        self.squares.append(([(8, do), (8, diff(rr, do)),
                              (1, l), (1, diff(rr, l))],
                             lin((Q(9, 5), I))))
        for e in [1, -1]:
            self.squares.append(([(10, do), (10, diff(rr, do))],
                                 lin((2, I), (-e*u, diff(dn, dy)))))

        def modes(rows, e):
            s, t = diff(rows[1], rows[0]), diff(rows[3], rows[2])
            return [lin((1, s), (e, t))] if e else [s, t]

        for k, e in ([(d, 0)] if d in (15, 20) else [(d, 1), (5*d, -1)]):
            p, h0, y, z, o = [modes(w, e) for w in (X, H, Y, Z, O)]
            if k % 2:
                for group in [p+h0, y+z, o]:
                    self.squares.append(([(k, x) for x in group], I))
            else:
                for j in (1, -1):
                    rows = [(k, lin((1, i), (j, l))) for i, l in zip(p+h0, y+z)]
                    rows.extend((2*k, i) for i in o)
                    self.squares.append((rows, lin((4, I))))

    def row(self, code):
        tag, *rest = code
        if tag in (0, 1, 2):
            i, = rest
            assert i >= 0
            v = self.A[i] if not tag else self.E[i]
            if tag == 2:
                v = lin((-1, v))
        else:
            i, *data = rest
            assert i >= 0
            t = [Q(l, GRID) for l in data]
            if tag == 3:
                group, bound = self.squares[i]
                assert len(t) == len(group) and max(map(abs, t)) <= 10
                v = lin((-1, bound),
                        (-sum(k*l*l for l, (k, x) in zip(t, group)), I),
                        *((2*k*l, x) for l, (k, x) in zip(t, group)))
            else:
                assert tag == 4 and len(t) == 4
                x, y, upper = self.cauchy[i]
                v = lin((-upper, I),
                        *((2*l, f) for l, f in zip(t, y)),
                        *((-l*l, f) for l, f in zip(t, x)))
        # Rounding on F affects only the constant in the Cauchy
        # supports. For all other supports |t| <= 10.
        return lin((1, v), (-TOL, I))


def algebraic_floor(K, v):
    """A scaled lower bound with strict error < 1 in the scaled units."""
    l, h = 0, (1+v[0]//4)*FLOOR
    z = scale(v, FLOOR)
    while l+1 < h:
        m = (l+h)//2
        if K.sign(minus(z, scale(ONE, m))) >= 0:
            l = m
        else:
            h = m
    assert K.sign(minus(z, scale(ONE, l))) >= 0
    assert K.sign(minus(z, scale(ONE, h))) < 0
    return l


def index(K, v):
    # |Norm_F((v-tau v)/sqrt(Delta))|^2.
    g = minus(v, conjugate(v))
    h = K.elementary(g)[-1]
    n = 16**4*(K.disc//25)
    assert h % n == 0 and h >= 0
    m = isqrt(h//n)
    assert m*m*n == h
    return m


@lru_cache(None)
def d_numbers(c, limit, cap):
    """All TP integral d-numbers with trace <= limit and norm <= cap."""
    K = field(c)
    out = {}
    for w, n in rays(K, *([limit**4]*3)):
        if n > cap or w[0] > 4*limit:
            continue
        assert K.elementary(w)[-1] == n*16**4
        assert all(K.sign(v) > 0 for v in K.orbit(w))
        for k in range(1, min(4*limit//w[0], isqrt(isqrt(cap//n)))+1):
            t = scale(w, k)
            if t in out:
                continue
            vals = tuple(algebraic_floor(K, v) for v in K.orbit(t))
            for i, v in enumerate(K.orbit(t)):
                step = ((0, 1, 2, 3), (1, 0, 3, 2),
                        (2, 3, 1, 0) if K.cyclic else (2, 3, 0, 1),
                        (3, 2, 0, 1) if K.cyclic else (3, 2, 1, 0))[i]
                out[v] = n*k**4, tuple(vals[j] for j in step)
    return out


def first(c, mode):
    K = field(c)
    for v, (n, f) in sorted(d_numbers(c, 750, 400000).items()):
        if f[0] >= FLOOR or f[0] > min(f):
            continue
        if f[1] >= (7 if mode else 700)*FLOOR:
            continue
        if f[2]+f[3] >= (453 if mode else 37)*FLOOR:
            continue
        if v == conjugate(v):
            continue
        yield v, f, index(K, v)


@lru_cache(None)
def row(B, code):
    return B.row(code)


def certificate(B, data, test=None):
    """A consequence, rounded down with a uniform allowance for Y,Z."""
    pieces = []
    for w, *rest in data:
        assert type(w) == int and w > 0
        if rest == [5]:
            assert test is not None
            f = test
        else:
            assert all(type(t) == int for t in rest)
            f = row(B, tuple(rest))
        pieces.append((w, f))
    v = lin(*pieces)
    # Y,Z have absolute value at most 2. The other variables are nonnegative.
    return tuple(x//1 for x in v[:-1])+(v[-1]//1-16,)


def positive(v, f, g=None):
    """Eliminate O and optionally H using intervals. X,H lie in [0,1]."""
    h = (v[20]-2*sum(map(abs, v[8:16])))*FLOOR
    for i in range(4):
        p = v[i]*FLOOR+v[16+i]*(f[i]+int(v[16+i] < 0))
        if g is None:
            h += min(0, v[4+i])*FLOOR
        else:
            p += v[4+i]*(g[i]+int(v[4+i] < 0))
        h += min(0, p)
    return h > 0


def trial(i, lower, value):
    s = 1 if lower else -1
    return lin((s, H[i]), (-s*value, X[i]))


def second(c, m, f, limits, trace, cap):
    K = field(c)
    for w, (n, g) in sorted(d_numbers(c, trace, cap).items()):
        j = isqrt(n)
        if j*j != n or m % j:
            continue
        if f[0]*g[1] > (f[1]+1)*(g[0]+1):
            continue
        if any(x > hi*FLOOR or x+1 < lo*FLOOR
               for x, (lo, hi) in zip(g[1:], limits)):
            continue
        if index(K, w) % j:
            continue
        yield w, g


def verify(c, mode, data):
    B = Bounds(mode, c)
    simple, boundary, trace, cap = data
    assert 0 < trace <= 20000 and 0 < cap <= 100000
    cuts = [certificate(B, x) for x in simple]
    count = [0, 0, 0]
    for v, f, m in first(c, mode):
        count[0] += 1
        if any(positive(h, f) for h in cuts):
            continue
        count[1] += 1
        bundle, extra = boundary[str(v)]
        assert len(bundle) == 3
        limits = []
        for i, pair in enumerate(bundle, 1):
            assert len(pair) == 2
            x = []
            for lower, (value, proof) in zip((True, False), pair):
                l = Q(*value)
                assert positive(certificate(B, proof, trial(i, lower, l)), f)
                x.append(l)
            assert 0 < x[0] <= x[1]
            limits.append(x)
        assert 0 < m*m <= cap
        assert (m*m/(limits[0][0]*limits[1][0]*limits[2][0])
                +sum(hi for lo, hi in limits)) <= trace
        for w, g in second(c, m, f, limits, trace, cap):
            count[2] += 1
            assert positive(certificate(B, extra[str(w)]), f, g)
    return count


def run():
    data = json.loads(Path(__file__).with_suffix('.json').read_text())
    counts = [verify(c, i, data[str((c, i))]) for c in CONDUCTORS for i in (0, 1)]
    print("Fibonacci opposite pairs (xi, after cuts, delta):", counts)
    print("Fibonacci opposite pairs, totals:", list(map(sum, zip(*counts))))


if __name__ == "__main__":
    run()
