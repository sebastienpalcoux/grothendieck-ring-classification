"""The unramified binary factor in the degree-eight field of conductor 85."""
from fractions import Fraction as F
from itertools import product
from math import isqrt, prod

from octic_units import I, S, basis, expdiff, lattice
from octthird import profiles

# Group labels are 2a+b, a modulo 4 and b modulo 2.
G = range(8)
MODES = ((5, 4, 4), (17, 4, 2), (85, 0, 6), (17, 0, 4),
         (85, 4, 0), (17, 4, 6), (85, 0, 2))


def plus(i, j):
    return 2*((i//2+j//2) % 4)+(i+j) % 2


def exact(x):
    a = x.hi//S
    assert (a-1)*S < x.lo <= a*S < (a+1)*S
    return a


def det(M):
    if not M:
        return 1
    return sum((-1)**i*x*det([r[:i]+r[i+1:] for r in M[1:]])
               for i, x in enumerate(M[0]) if x)


def unit_data():
    # Traces against a basis of odd discriminant.
    r = I(17).sqrt()
    y, z = (17+4*r).sqrt(), (17-4*r).sqrt()
    t = [(1-r-y+z)/4, (1+r-z-y)/4,
         (1-r+y-z)/4, (1+r+z+y)/4]
    b = [(1+I(5).sqrt())/2, (1-I(5).sqrt())/2]
    f = [x*u for x in t for u in b]
    T = [[f[plus(i, j)] for j in G] for i in G]
    def tr(x):
        return [exact(sum(s*u for s, u in zip(x, row))) for row in T]
    M = [tr(x) for x in T]
    D = det(M)
    assert D == 15085980625
    C = [[(-1)**(i+j)*det([r[:j]+r[j+1:] for k, r in enumerate(M) if k != i])
          for i in G] for j in G]
    td = tr([I(1)]*8)
    assert td == [1]*8
    def powers(v):
        def monomial(row):
            a = prod(prod([x]*abs(k)) if k > 0 else I(1)/prod([x]*(-k))
                     if k else I(1) for x, k in zip(row, v))
            return a.sqrt().sqrt()
        X = [monomial(row) for row in E]
        # Reconstruct a proposed positive fourth root and verify it:
        # Y^4-D^4 X^4 belongs to the order of integers, so its integral
        # traces suffice. No equality of rounded approximations is used.
        u = tr(X)
        c = [sum(s*t for s, t in zip(row, u)) for row in C]
        Y = [sum(z*row[i] for z, row in zip(c, T)) for i in G]
        assert all(y.lo > 0 for y in Y)
        assert not any(tr([prod([y]*4)-prod([x]*4)*D**4
                           for x, y in zip(X, Y)]))
        return tr([prod([x]*15) for x in X])
    w, E, action = basis(4, tuple((d, t) for d, t, u in MODES))
    L = lattice(4, w, E, action)
    assert len(L) == 7
    return [[[r-1 for r in powers(expdiff(w, action, g, a))]
             for g in G] for a in L]


def subs():
    for n in range(1, 128):
        H = [0]+[i+1 for i in range(7) if n >> i & 1]
        if all(plus(i, j) in H for i in H for j in H):
            yield H


def bound(H, U):
    assert all(a % 4 == 0 for row in U for col in row for a in col)
    # V=U_g^15. Work on H, so U_g is the inverse of V modulo 16.
    sums = [[sum(row[i][j] for i in H) for j in G] for row in U]
    possible = {(len(H),)*8}
    for row in sums:
        possible = {tuple((x+n*y) % 16 for x, y in zip(prev, row))
                    for n in range(4) for prev in possible}
    assert (0,)*8 not in possible
    return max(t for t in range(4) if
               any(all(a % 2**t == 0 for a in row) for row in possible))


def phase(j, i):
    return (j//2*(i//2)+2*(j % 2)*(i % 2)) % 4


def rows(H, k):
    q = 2**k
    pairs = []
    for i in H:
        j = next(j for j in H if plus(i, j) == 0)
        if i >= j and i:
            pairs.append(tuple(sorted({i, j})))
    for t in (0, 1):
        for x in product(range(-q+t, q+1, 2), repeat=len(pairs)):
            a = [0]*8
            for v, block in zip(x, pairs):
                for i in block:
                    a[i] = v
            a[0] = q-sum(a)
            if a[0] % 2 != t or sum(v*v for v in a) > q*q:
                continue
            r = [F(sum(a[i]*(1, 0, -1, 0)[phase(j, i)] for i in G), q)
                 for j in G]
            if 2*min(r) < -1 or max(r) > 1:
                continue
            if k >= 2 and any(all(r[j] == 1 for j in G if phase(j, h) == 0)
                              for h in (1, 4, 5)):
                continue
            yield tuple(r)


def cost(r, a, b, c):
    def mode(j, d, t, u):
        def upper(x):
            def square(h):
                z = [h*x*a, F(0), F(0), F(0)]
                z[t//2] += h*b
                z[u//2] += x*c
                return (z[0]-z[2])**2+(z[1]-z[3])**2
            f = max(square(h) for h in (F(1), F(-1, 3)))/d
            Q = 10**9
            return F(1+isqrt(int(f*Q*Q)), Q)
        return ((1+2*r[j])*upper(F(1))+(2-2*r[j])*upper(F(-1, 2)))/3
    return (sum(mode(i, *v) for i, v in enumerate(MODES, 1))+F(c, 7))/(a+b)


def run():
    assert (4, MODES) in profiles()
    U = unit_data()
    out = []
    for H in subs():
        t = bound(H, U)
        out.extend(r for k in range(1, t+1) for r in rows(H, k))
    print('Binary caps at conductor 85', len(out),
          max(int(10**6*min(cost(r, *w) for w in ((1, 1, 0), (16, 5, 4))))
              for r in out))
    assert len(out) == 134
    assert all(min(cost(r, *w) for w in ((1, 1, 0), (16, 5, 4))) < F(988, 1000)
               for r in out)


if __name__ == '__main__':
    run()
