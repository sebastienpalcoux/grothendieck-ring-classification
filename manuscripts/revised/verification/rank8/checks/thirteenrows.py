"""The two pairs of based rings at quadratic discriminant thirteen.

Use the displayed character rows of the manuscript. Real cubic entries
are integrated with the trace form in the integral basis 1,r,r^2-2.
"""
from fractions import Fraction as Q
from itertools import combinations_with_replacement, permutations, product

I = range(8)
TRIPLES = tuple(combinations_with_replacement(I, 3))


def cubic_trace(i, j, k, x, y, z):
    v = 0
    for a, b, c in ((i, j, k), (j, k, i), (k, i, j)):
        v += x[a]*(x[b]*x[c]+6*(y[b]*y[c]+z[b]*z[c])-3*(y[b]*z[c]+z[b]*y[c]))
        v += (6*y[a]*y[b]*z[c]-3*z[a]*z[b]*y[c]
              - y[a]*y[b]*y[c]-z[a]*z[b]*z[c])
    return v


def coefficients(dim, A, B, h, X, Y, Z, cubic):
    """dim gives a+b*sqrt(13) including the unit."""
    def one(i, j, k):
        a, b = dim[i]
        u, v = dim[j]
        r, s = dim[k]
        w = a*u+13*b*v
        t = a*v+b*u
        # Trace after multiplication by 1/D = 5/36 - sqrt(13)/26.
        value = Q(5*(r*w+13*s*t), 18)-(s*w+r*t)
        value += Q(A[i]*A[j]*A[k], 4)+Q(B[i]*B[j]*B[k], 36)+Q(h[i]*h[j]*h[k], 9)
        if cubic:
            return value+Q(cubic_trace(i, j, k, X, Y, Z), 9)
        return value+Q(sum(g[i]*g[j]*g[k] for g in (X, Y, Z)), 9)
    out = [[[0]*8 for _ in I] for _ in I]
    for i, j, k in TRIPLES:
        z = one(i, j, k)
        if z < 0 or z.denominator != 1:
            return None
        for a, b, c in permutations((i, j, k)):
            out[a][b][c] = int(z)
    return out


def data(first):
    if first:
        dim = ((1, 0), (3, 1), (3, 1), (3, 1), (4, 1), (18, 5), (19, 5), (21, 6))
        A = (1, 0, 0, 0, -1, -1, 0, 1)
        B = (1, 2, 2, 2, -3, 1, 2, -3)
        h = (1, 1, 1, 1, 2, -1, 0, 0)
        x = (1, 0, 0, 0, 0, 1, -1, 0)
        pos = (1, 2, 3)
    else:
        dim = ((1, 0), (7, 2), (11, 3), (11, 3), (11, 3), (12, 3), (17, 5), (18, 5))
        A = (1, -1, 0, 0, 0, -1, 0, 1)
        B = (1, 3, 2, 2, 2, -3, -2, -1)
        h = (1, 2, -1, -1, -1, 0, 0, 1)
        x = (1, 0, 0, 0, 0, 0, 1, -1)
        pos = (2, 3, 4)
    return dim, A, B, h, x, pos


def candidates():
    for first, cubic in product((False, True), (True, False)):
        dim, A, B, h, x, pos = data(first)
        if cubic:
            X = x
            Y, Z = (tuple((i == p)-(i == pos[2]) for i in I) for p in pos[:2])
        else:
            X, Y, Z = (tuple(x[i]+3*(i == p)-(i in pos) for i in I) for p in pos)
        N = coefficients(dim, A, B, h, X, Y, Z, cubic)
        assert N is not None
        key = ('thirteen16' if first else 'thirteen10')+('C' if cubic else 'R')
        yield key, N
