"""Remaining spherical quartic range with a single unequal quadratic pair.

The input is the finite set of fields from quarticthird and the bounded
quadratic rays of quarticonegenuine. All computations use exact fractions,
integer Gram matrices and outward bounds for square roots.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import combinations, combinations_with_replacement, product
from quarticfourbound import pos
from math import gcd, isqrt, lcm, prod
from quarticfour import (ds, factors, oddpart, ordp, root, windows, split,
                         cyclic, THREE)
from quarticonegenuine import R1, elig, evsmall, gain, prices2
from quartictwopairs import averages, square_at
from quarticbigpole import pre
from quarticlarger import ab
from quarticrat import upper
from octthird import joint, R as SCALE

K15 = (5, 15, 15)
K20 = (5, 20, 20)
K16 = (8, 16, 16)
K24 = (8, 12, 24)


@cache
def companions(w, a, g):
    """All h, discriminant pairs with the required odd square class."""
    H = set()
    for b in range(1, a+1, 2):
        if a % b:
            continue
        for k in (1, 2):
            base = k*oddpart(w*g*b)
            for j in range(1, 1+isqrt(9999//base)):
                h = base*j*j
                if g <= h and (g % 4 == 2) == (h % 4 == 2):
                    H.add((h, 0))
    for D in elig(g):
        if a % oddpart(abs(D)*w) == 0:
            H.add((g, D))
    return sorted(H)


def odd(M, p, g, h, D):
    d, v, X, Y, m = M
    s = 1-F(X, m*v)-F(1, g)-F(1, h)
    for l in factors(g*h):
        if l == 2 or m*v % l == 0:
            continue
        if not square_at(cyclic(p)*d*v*(abs(D) if D else g*h), l):
            return False
        if ordp(s.denominator, l) != max(ordp(g, l), ordp(h, l)):
            return False
        if (l == 3 and ds(p) == K15 and not D
                and ordp(g, 3) % 2 == ordp(h, 3) % 2 == 0):
            return False
    return True


def lengths(M):
    d, v, X, Y, m = M
    base = 1-F(X, v*m)
    for p, i in pre(d):
        disc = prod(ds(p))
        if any((e-int(disc % l == 0)) % 2 for l, e in factors(m).items()
               if l > 2 and d*X*Y % l):
            continue
        top = min(upper(p, gain(M)),
                  ab(p, i, 1, 0)[0]+root(F(1, d)-2*d*F(Y, m*v)**2))
        for g in range(8, 500):
            if base-F(2, g) > top:
                break
            for h, D in companions(d*v, cyclic(p), g):
                s = base-F(1, g)-F(1, h)
                if s > top:
                    break
                if s < F(1, 4):
                    continue
                if (any(t % 2 for t in ds(p))
                        and ordp(d*v*disc*(abs(D) if D else g*h)) % 2):
                    continue
                if (d == 5 and v == 1 and m % 25 and g*h % 5
                        and (m % g or m % h)):
                    continue
                if odd(M, p, g, h, D):
                    yield M, p, i, g, h, D


def common(M, p, g, h, D):
    """The two rational rows necessarily agree in dyadic residue."""
    if D or g % 2 or h % 2:
        return False
    z = F(M[2], M[1]*M[4])
    return g % 4 == 2 or (not split(p)
        and all((z+F(1, l)).denominator % 2 == 0 for l in (g, h)))


def values(g, h, D, together, fixed):
    if D:
        for r in averages(g, D):
            if g == 10 and D == 5 and r % 4:
                continue
            yield F(r, 2), F(r, 2)
    else:
        for t, u in product(R1(g), R1(h)):
            if g == h and t > u:
                continue
            if fixed and h*(t-1)+g*(u-1):
                continue
            if together and (g+h-2*(t-u)) % 8:
                continue
            yield t, u


def cap(A):
    M, p, i, g, h, D = A
    c = gain(M)
    if g == 8:
        c = min(c, F(2, 5) if D or (h == g and common(M, p, g, h, D))
                else F(16, 33))
    return c


def second(A, trials):
    M, p, i, g, h, D = A
    d, v, X, Y, m = M
    z = F(X, v*m)
    s = 1-z-F(1, g)-F(1, h)
    L = s*s+2*z*z+F(4, g*g)+F(4, h*h)
    if 2*L > 1+s or s > upper(p, cap(A)):
        return
    together = common(M, p, g, h, D)
    fixed = (g % 4 == 2 or (m % 2 == 0 and d*X*Y % 2))
    bonus = F(1, 2) if M == (5, 5, 5, 1, 3) else 0
    lo = max(abs(2*s-1), 3*L-1-s, 4*s-3+2*(1-s)**2/(1-L))
    hi = min([F(1)]+[(c+cap(A)+F(1, 2)-bonus-(l+1)*s)/(n+F(1, 2))
                    for l, n, c in windows(p)[1]])
    if lo > hi:
        return
    for a, j, b, q, E in trials:
        budget = 8-2*(D < 0)-E
        if budget < 0:
            continue
        err = root((F(1, g)+F(1, h))*budget)
        if 1-b-err > hi or 1-b+err < lo:
            continue
        bounds = prices2(p, i, F(Y, m*v), q)
        if not bounds:
            continue
        lower = max([lo]+[l*s-c for l, n, c in bounds if n == -1])
        upperQ = min([hi]+[c-l*s for l, n, c in bounds if n == 1])
        if lower > upperQ:
            continue
        for t, u in values(g, h, D, together, fixed):
            Q = 1-b-F(t, g)-F(u, h)
            if not lower <= Q <= upperQ:
                continue
            if g == 10 and D == 5 and t == 2 and ds(p) in (K15, K20):
                continue
            if Q*Q+2*b*b+4*(F(t, g)**2+F(u, h)**2) > 1:
                continue
            if Q*Q/s+F(t*t, g)+F(u*u, h) > budget:
                continue
            lam = 1+Q-2*s
            if 4*(F(t-2, g)**2+F(u-2, h)**2)+2*(b-2*z)**2 > lam*(3-lam):
                continue
            if lam == 0 and any(k & (k-1) for k in (g, h, z.denominator)):
                continue
            R = max(5*s-2*Q-2, s+(Q-1)/2+bonus, 4*L-s-Q-1, 12*L-5*s-3*Q-3)
            if g*h*v*m % 3:
                R = max(R, s)
            if g == h == 8 and t == u == 2:
                R = max(R, s+(Q-1)/2+F(1, 6))
            if R > 1 or any(l*s+n*Q+R > c+cap(A) for l, n, c in windows(p)[1]):
                continue
            yield a, j, t, u


def first(counts):
    pairs = defaultdict(list)
    for M, a, j, z, b, q, E in evsmall():
        if z > F(5025, 100000) and gain(M):
            pairs[M].append((a, j, b, q, E))
    counts['pairs'] = len(pairs)
    for M in pairs:
        for A in lengths(M):
            counts['lengths'] += 1
            for row in second(A, pairs[M]):
                counts['second'] += 1
                yield A, row


# The first entries of the real third rotation on each orbit sum.
@cache
def rational_third(f, size):
    if f % 3:
        return (F(size, f),)
    # k is twice the real trace in the orbit sum.
    return tuple(F(k, 2*f) for k in range(-2*f, 2*f+1, 3)
                 if 4*k*k+(size*f-2*k)**2 <= 4*size*f*f)


@cache
def quadratic_third(M):
    d, v, X, Y, m = M
    if m*v % 3:
        return ((F(X, m*v), F(Y if d % 3 == 1 else -Y, m*v)),)
    step = 3 if d % 3 else 1
    out = []
    # Work with twice the real third rotation throughout.
    M2 = 2*m
    assert M2 % step == 0
    for i in range(-M2, M2+1, step):
        if 4*i*i+(M2-2*i)**2 > 2*M2*M2:
            continue
        for j in range(-2*M2, 2*M2+1, step):
            if 8*j*j > (4 if d % 3 else 9)*M2*M2:
                continue
            a = F(X*i-Y*j, 2)
            b = F(Y*i, 2)-F(X*j, 2*d)
            if b % step or a % step or (a-(d % 2)*b) % 2:
                continue
            out.append((F(i, M2), F(j, d*M2)))
    return tuple(out)


DIRS = (tuple((l, n, 20) for l, n in THREE)
        + ((2, 1, 0), (2, -1, 0), (1, 0, 0), (0, 1, 0), (4, 1, 0),
           (3, 1, 0), (3, 2, 0), (0, 0, 1), (1, 0, 1), (2, 0, 1),
           (0, 1, 1), (1, 1, 1), (1, -1, 1), (2, -1, 1), (-1, 1, 1),
           (3, -1, 1), (-3, 0, 2)))


@cache
def costs(p, i):
    return [(l, n, k, F(sum(joint(*ch, l, n, k) for r, ch in enumerate(p)
                            if r != i), SCALE)+F(1, 10**6),
             F(joint(*p[i], l, n, k), SCALE)**2) for l, n, k in DIRS]


def moments(A, row):
    M, p, i, g, h, D = A
    a, j, t, u = row
    d, v, X, Y, m = M
    z = F(X, m*v)
    b = F(X*a-d*Y*j, 2*m*v)
    return (1-z-F(1, g)-F(1, h), 1-b-F(t, g)-F(u, h),
            F(Y, m*v), F(a*Y-j*X, 2*m*v))


def third(A, row):
    M, p, i, g, h, D = A
    d, v, X, Y, m = M
    s, Q, p0, q0 = moments(A, row)
    L = s*s+F(4, g*g)+F(4, h*h)+2*F(X, v*m)**2
    lower = max(5*s-2*Q-2, s+(Q-1)/2, 4*L-s-Q-1, 12*L-5*s-3*Q-3)
    c0 = cap(A)
    ranges = [rational_third(g, 2)] if D else [rational_third(g, 1),
                                              rational_third(h, 1)]
    for counts in product(*ranges):
        for c, r0 in quadratic_third(M):
            R = 1-sum(counts)-c
            if not lower <= R <= 1:
                continue
            for l, n, k, H, J in costs(p, i):
                b = J-2*d*(l*p0+n*q0+k*r0)**2
                w = l*s+n*Q+k*(R-c0)-H
                if b < 0 or (w > 0 and w*w > b):
                    break
            else:
                yield counts+(c,), r0


# UPPER TRIANGULAR GRAM MATRICES. Each orbit sum gives a column represented
# by one entry per orbit, in the order P, G, H, C or P, GH, C.


@cache
def pairs(n):
    return tuple(combinations_with_replacement(range(n), 2))


def psd(A):
    if len(A) == 3:
        return A[0] >= 0 and A[2] >= 0 and A[0]*A[2] >= A[1]**2
    return pos(A)


def form(X, W):
    return tuple(W[i+1]*X[j][i+1] for i, j in pairs(len(X)))


def gram(X, W):
    return tuple(sum(w*x*y for w, x, y in zip(W, X[i], X[j]))
                 for i, j in pairs(len(X)))


def multiple(X, t):
    return tuple(tuple(x*t for x in col) for col in X)


def intersection(st, a, b, m):
    """Intersect r+q Z with ax = b modulo m."""
    r, q = st
    u, v = a*q, b-a*r
    d = gcd(u, m)
    if v % d:
        return None
    m //= d
    return r+q*((v//d*pow(u//d, -1, m)) % m), q*m


def trace_test(data, cols):
    scale, start, weights, shift = data
    t, u = (0, start), (0, 1)
    for col in cols:
        u = intersection(u, col[0], -shift*col[-1], scale)
        if u is None:
            return False
    for X, Y in combinations_with_replacement(cols, 2):
        b = sum(w*x*y for w, x, y in zip(weights, X[1:], Y[1:]))
        t = intersection(t, X[0]*Y[0], -b, scale*scale)
        if t is None:
            return False
    return True


def matrices(A, firstcol, k, scale, W, fixed=None):
    """Fill the off-diagonals in order. The induction sum fixes each diagonal."""
    M, p, _, g, h, D = A
    m, v = M[4], M[1]
    n = len(firstcol)
    lengths = (g, m) if D else (g, h, m)
    isolated = (g, m*v) if D else (g, h, m*v)
    indices = list(combinations(range(n), 2))
    def choices(i, j):
        if fixed is not None and (isolated[i] % 3 or isolated[j] % 3):
            return (fixed[i][1+j],)
        step = (2 if k == 3 else 1)*gcd(lengths[i], lengths[j])
        v0 = scale//step
        if k == 2 and not D:
            if any(lengths[t] % 2 == 0 and (lengths[t]*v0//scale) % 2
                   for t in (i, j) if t < 2):
                v0 *= 2
        if k == 3 and not D:
            # At a singleton of length f divisible by three, test 3 | 2f U.
            # This can already hold for every multiple of 1/step.
            if any(lengths[t] % 3 == 0 and (2*lengths[t]//step) % 3
                   for t in (i, j) if t < 2):
                v0 *= 3
        return range(-(scale//v0)*v0, scale+1, v0)
    for off in product(*(choices(i, j) for i, j in indices)):
        assert all((t*scale) % 1 == 0 for t in firstcol)
        X = [[int(t*scale)]+[0]*n for t in firstcol]
        for (i, j), x in zip(indices, off):
            X[i][j+1] = x
            X[j][i+1] = W[1+j]*x//W[1+i]
        for i in range(n):
            r = W[i+1]*scale-sum(w*x for w, x in zip(W, X[i]))
            assert r % W[i+1] == 0
            X[i][i+1] = r//W[i+1]
            if k == 3:
                if isolated[i] % 3 and tuple(X[i]) != fixed[i]:
                    break
                if not D and not isolated[i] % 3 and i < 2:
                    if 2*lengths[i]*X[i][1+i] % (3*scale):
                        break
            if sum(w*x*x for w, x in zip(W, X[i])) > W[1+i]*scale**2:
                break
        else:
            yield tuple(map(tuple, X))


FACES = ((1, -2, -1, 2), (1, -1, 1, -1), (1, 1, -1, -1),
         (1, 2, 1, 2), (2, -5, 2, 1), (2, 7, 2, 1))


def columns(A, row, candidates):
    M, p, _, g, h, D = A
    a, j, t, u = row
    d, v, X, Y, m = M
    W = (4, 2, 2) if D else (4, 1, 1, 2)
    n = len(W)-1
    lengths = (g, m*v) if D else (g, h, m*v)
    scale = 2*lcm(g, h, 2*m*v)
    tr = 4 if ds(p) in (K16, K24) else 2 if prod(ds(p)) % 2 == 0 else 1
    weights = (2*g, m*X) if D else (g, h, m*X)
    data = scale, lcm(g, h, m)*tr, weights, d*Y*Y//v
    I = tuple(int(i == j)*W[i+1]*scale for i, j in pairs(n))
    z, b = F(X, v*m), F(a*X-d*Y*j, 2*v*m)
    S0 = (F(2, g), z) if D else (F(1, g), F(1, h), z)
    V0 = (F(2*t, g), b) if D else (F(t, g), F(u, h), b)
    together = common(M, p, g, h, D)
    def part(firstcol, k):
        for L in matrices(A, firstcol, k, scale, W):
            if k == 1 and together:
                if any((g*x-h*y) % (2*scale) for x, y in zip(L[0], L[1])):
                    continue
            B, G = form(L, W), gram(L, W)
            if k == 1 and not psd(tuple((i+x)*scale-2*r for i, x, r in zip(I, B, G))):
                continue
            if k == 2 and not psd(tuple(i*scale-r for i, r in zip(I, G))):
                continue
            if trace_test(data, L):
                yield L, B
    Slist = list(part(S0, 1))
    if not Slist:
        return
    Vlist = list(part(V0, 2))
    for (S, B), (V, C) in product(Slist, Vlist):
        if any((lengths[i] % 2 or lengths[j] % 2) and S[i][1+j] != V[i][1+j]
               for i, j in combinations(range(n), 2)):
            continue
        if together and any((g*g*x+h*h*y-2*(g*r-h*s)) % (8*scale)
                            for x, y, r, s in zip(S[0], S[1], V[0], V[1])):
            continue
        if not trace_test(data, S+V):
            continue
        if any(not psd(tuple(i+y+k*x for i, x, y in zip(I, B, C))) for k in (-2, 2)):
            continue
        Z = tuple(tuple(4*x-y for x, y in zip(r, s)) for r, s in zip(S, V))
        if not psd(tuple((5*i+4*y)*scale-r for i, y, r in zip(I, C, gram(Z, W)))):
            continue
        for firstcol, r0 in candidates:
            for U in matrices(A, firstcol, 3, scale, W, S):
                H = form(U, W)
                if any(not psd(tuple(e*i+f*x+k*y+l*z for i, x, y, z in zip(I, B, C, H)))
                       for e, f, k, l in FACES):
                    continue
                if not psd(tuple(i*scale-r for i, r in zip(I, gram(U, W)))):
                    continue
                if trace_test(data, S+V+multiple(U, 2)):
                    yield 1-sum(firstcol), r0
                    break


# Short structural exclusions in the remaining table.
def local(A, row):
    M, p, i, g, h, D = A
    a, j, t, u = row
    d, v, X, Y, m = M
    fields = ds(p)
    if g == 11:
        assert h == 11 and not D and prod(fields)*m*v % 11
        return 'eleven'
    assert g == 8 and t == 2
    if M == (5, 5, 5, 1, 3) and fields == K15:
        assert not D and h in (8, 72)
        return 'three'
    if M == (5, 5, 5, 1, 5) and fields == (5, 8, 40):
        assert h == 8 and u == 2
        return 'five'
    if M == (8, 2, 4, 1, 8) and D:
        assert abs(D) == h == 8 and fields in (K24, K16)
        return 'eight'
    if d == v == 5 and m % 5 == 0 and fields in (K15, K20):
        assert not D and h == 8
        k = 5**ordp(m, 5)
        assert (m*X//d) % (k*k) or j % k
        return 'inertia'
    z = F(X, v*m)
    if z.denominator % 2 == 0:
        assert not split(p) and (z+F(1, g)).denominator % 2 == 0
        assert h % 2 or (z+F(1, h)).denominator % 2 == 0
        assert d in (5, 8) and (not D or abs(D) == 8)
        J2 = m*X//d
        B2 = (m*X+(d % 2)*(J2-2*m*Y))//4
        if d == 5 and (J2-2*j) % 8:
            return 'half difference'
        if (B2+(4 if D else g)-(a-d%2*j+2*t)) % 8:
            return 'half sum'
    assert not D and h == 8 and u == 2
    return 'last'


def dot(X, Y):
    return sum(x*y for x, y in zip(X, Y))


@cache
def tails(n, t, k):
    if k == 0:
        return [()] if n == t == 0 else []
    if t*t > k*n or (t-n) % 2:
        return []
    return [(j,)+x for j in range(-isqrt(n), isqrt(n)+1)
            for x in tails(n-j*j, t-j, k-1)]


def frames(data, parity, rows=()):
    if not data:
        if parity and any(sum(r[j] for r, k in zip(rows, parity) if k) % 2
                          for j in range(8)):
            return
        yield rows
        return
    n, t, a = data[0]
    order = [j for j in range(6) if all(z[1+j] == z[2+j] for z in rows)]
    for tail in tails(n-a*a, t-a, 7):
        if any(tail[j] > tail[j+1] for j in order):
            continue
        r = (a,)+tail
        if all(dot(r, z) == 0 for z in rows):
            yield from frames(data[1:], parity, rows+(r,))


def inverse(A):
    n = len(A)
    X = [list(map(F, r))+[F(i == j) for j in range(n)] for i, r in enumerate(A)]
    for j in range(n):
        i = next((k for k in range(j, n) if X[k][j]), None)
        if i is None:
            return None
        X[i], X[j] = X[j], [x/X[i][j] for x in X[i]]
        for k in range(n):
            if k != j and X[k][j]:
                X[k] = [x-X[k][j]*y for x, y in zip(X[k], X[j])]
    return [r[n:] for r in X]


def minimum(rows):
    cols = list(zip(*rows))[1:]
    F0 = [r[1:] for r in rows]
    K = inverse([[dot(r, s) for s in F0] for r in F0])
    assert K and max(abs(x) for r in K for x in r) <= 10
    P = [[int(i == j)-dot(x, [dot(y, z) for z in K])
          for j, y in enumerate(cols)] for i, x in enumerate(cols)]
    best = None
    for k in range(1, 4):
        for J in combinations(range(7), k):
            B = inverse([[P[i][j] for j in J] for i in J])
            if not B:
                continue
            for signs in product((-1, 1), repeat=k-1):
                c = [dot(r, (1,)+signs) for r in B]
                y = [sum(r[j]*w for j, w in zip(J, c)) for r in P]
                if all(abs(a) >= 1 for a in y):
                    cost = dot(y, y)
                    if best is None or cost < best:
                        best = cost
    return best


FRAME_DATA = {
    (5, 5, 5, 1, 3, 3, 1): ((3, 1, 1), (3, 1, 0), (), 5, 13),
    (5, 5, 10, 4, 8, 8, 4): ((4, 0, 1), (4, 2, 0), (1, 1, 1, 1), 15, 24),
    (5, 5, 10, 4, 8, 20, 8): ((4, 2, 1), (4, 4, 0), (1, 1, 1, 1), 9, 24),
    (8, 1, 6, 2, 32, 36, 12): ((8, 6, 1), (16, -6, 1), (1, 1, 0, 1), 7, 18),
}


@cache
def frame_bound(key):
    A, B, parity, n, bound = FRAME_DATA[key]
    D = ((4, 2, 1), (4, 0, 0), A, B)
    vals = [minimum(rows) for rows in frames(D, parity)]
    assert len(vals) == n and min(v for v in vals if v is not None) == bound
    return F(4, bound)


# At the indicated conductor take both signs of these three vertices,
# divided by 6. The seven parameters in each certificate are in thousandths.
VERTICES = {5: [(6, -6, -6), (-2, 2, -6), (-3, -6, 3)],
            8: [(6, 0, -6), (-2, 0, -6), (0, 12, 0)]}
WEIGHTS = [(3000, 1000, 1970, -275, 475, -475, 840),
           (2200, 200, 2600, 600, 0, -600, 1400),
           (1550, 750, 1300, 150, -150, -250, 750),
           (2340, 840, 380, -120, -80, -100, 120),
           (6082, 3082, 7012, -1146, 2719, -1000, 2719),
           (2349, 768, 879, 246, 204, -415, 169)]


def estimate(A, row, R, r0, coeff):
    M, p, i, g, h, D = A
    d = M[0]
    s, Q, p0, q0 = moments(A, row)
    l, n, H, J, K, r, theta = (F(x, 1000) for x in coeff)
    b = (H, J, K)
    vertices = [tuple(F(w*y, 6) for y in v) for w in (1, -1) for v in VERTICES[d]]
    xi = max((dot(b, v)-r)**2/(2*theta)-dot((l, n, 1), v) for v in vertices)
    loss = xi+theta-2*d*dot(b, (p0, q0, r0))
    others = F(sum(joint(*ch, coeff[0], coeff[1], 1000)
                   for j, ch in enumerate(p) if i != j), 1000*SCALE)
    loss = loss*root(F(1, d)) if loss >= 0 else loss/root(d)
    return l*s+n*Q+R-others-loss-F(1, 10**7)


def nine_frame(congruent):
    rows = ((9,1,1),(9,1,1),(4,2,1),(4,2,0))
    values = [minimum(R) for R in frames(rows, ())
              if not congruent or all((x-y) % 3 == 0 for x,y in zip(R[0],R[1]))]
    assert len(values) == (7 if congruent else 21)
    assert min(v for v in values if v is not None) == (F(25,2) if congruent else F(99,8))


def nine_extra(A, row, entries):
    """Treat the surviving singletons of length nine."""
    M,p,i,g,h,D=A
    d,v,X,Y,m=M
    assert not D and h==9 and g in (8,9)
    if g==8:
        assert M==(8,2,4,1,8) and ds(p)==(8,16,16)
        return '8-9'
    if m % 3 == 0:
        assert M in ((5,5,10,4,9),(5,1,7,3,45))
        if m==45:
            assert ds(p)==(5,15,15)
            assert entries=={(F(13,30),-F(1,30)),(F(7,15),-F(1,15))}
            assert min(estimate(A,row,R,r,WEIGHTS[0]) for R,r in entries)>F(58,100)
        else:
            assert ds(p) in ((5,8,40), K20)
        return '9-9-3'
    if any(c[0]%3==0 for c in p):
        assert (M,row,ds(p)) in [
          ((5,5,5,1,4),(6,2,1,1),(5,12,60)),
          ((8,2,4,1,8),(8,2,1,1),(8,12,24))]
        assert entries=={(F(5,12),F(-1,20 if d==5 else 16))}
        R,r=next(iter(entries))
        lo=estimate(A,row,R,r,WEIGHTS[3 if d==5 else 2])
        assert lo > F(334 if d==5 else 390,1000)
        return '9-9-ramified'
    s,Q,p0,q0=moments(A,row)
    r0=-p0
    assert all(r==r0 for R,r in entries) and d in (5,8)
    R=1-F(X,m*v)
    J=[max(F(joint(*c,3,1,1),SCALE),2*root(F(1,c[0]))) for c in p]
    lo=3*s+Q+R-sum(j for k,j in enumerate(J) if k!=i)
    lo-=root(J[i]**2-2*d*(3*p0+q0+r0)**2)+F(1,10**7)
    assert lo>F(37,100)
    if lo<=F(4,7)+F(1,10**6):
        assert M==(5,5,5,1,4) and row==(6,2,1,1)
        assert ds(p) in ((5,8,40),(5,13,65)) and lo>F(32,99)+F(1,10**6)
    return '9-9-unramified',int(1000*lo)


def difference_nine(A, row):
    """Extra half-integral possibilities for the pair of trace 90."""
    M,p,i,g,h,D=A
    assert M==(5,5,10,4,9) and g==h==8 and D==0
    assert row==(18,8,2,2)
    assert ds(p) in ((5,8,40),(5,13,65),K20,(5,35,35))
    s,Q,p0,q0=moments(A,row)
    assert (s,Q,p0,q0)==(F(19,36),F(5,18),F(4,45),-F(4,45))
    assert i==0 and all(d%3 for d,t,u in p)
    cost=sum(max(F(joint(*c,3,1,1),SCALE),2*root(F(1,c[0]))) for c in p[1:])
    assert cost<=root(2)+F(1,10**8)
    # The projection argument in the concluding paragraph.
    B=(1,F(-1,2),0)
    V=VERTICES[5]+[(0,0,12)]
    xi=max((dot(B,v)+F(1,2))**2*F(2,3)-dot((3,1,1),v)
           for a in V for w in (-1,1) for v in [tuple(F(w*y,6) for y in a)])
    assert xi==F(13,6)
    loss=xi+F(3,4)-10*dot(B,(p0,q0,0))
    assert loss==F(19,12)
    assert 3*s+Q+F(3,4)-cost-loss*root(F(1,5))-F(1,10**7)>F(488,1000)


def verify(T):
    counts = Counter()
    histogram = defaultdict(list)
    nines=[]
    extra=0
    nine_frame(False)
    nine_frame(True)
    for (A, row), L in T:
        M, p, i, g, h, D = A
        if h==9:
            k=nine_extra(A,row,L)
            if isinstance(k,tuple):
                k,v=k
                nines.append((M[0],M[2],M[-1],ds(p),row[0],v))
            counts[k]+=1
            continue
        if M==(5,5,5,1,3) and h in (32,40):
            assert not D and g==8 and ds(p)==K15 and all(r for R,r in L)
            counts['three-difference']+=1
            continue
        if M==(5,5,10,4,9) and g==h==8:
            for item in L-{(F(5,12),-F(1,15))}:
                assert item in ((F(5,12),-F(2,15)),(F(7,12),-F(1,10)))
                difference_nine(A,row)
                extra+=1
            L=L & {(F(5,12),-F(1,15))}
            if not L:
                counts['trace-90']+=1
                continue
        kind = local(A, row)
        counts[kind] += 1
        if kind != 'last':
            continue
        assert len(L)==1
        if not split(p):
            z = F(M[2], M[4]*M[1])
            assert (z+F(1, g)).denominator % 2 == 0
        cap0 = F(16, 33) if split(p) else F(2, 5)
        key = M+row[:2]
        if key in FRAME_DATA:
            assert not split(p)
            if M[4] in (8, 32):
                assert F(M[2], M[4]*M[1]).denominator % 2 == 0
                assert (F(M[2], M[4]*M[1])+F(1, 8)).denominator % 2 == 0
            cap0 = frame_bound(key)
        R, r0 = next(iter(L))
        lower = max(estimate(A, row, R, r0, coeff) for coeff in WEIGHTS)
        assert lower > cap0+F(1, 1000)
        histogram[M[0], M[2], M[4], row[0]].append((ds(p)[1], lower, cap0))
    print('  local tests', sorted(counts.items()))
    print('  two nines, d X m conductors a lower bound', sorted(nines))
    print('  extra trace-90 rotation choices', extra)
    assert len(nines)==8 and extra==7 and counts['last']==16
    for key, lines in sorted(histogram.items()):
        print('  d,X,m,a', *key, 'middle conductor, lower and upper in thousandths',
              [(k, int(1000*l), -int(-1000*u//1)) for k, l, u in sorted(lines)])


def run():
    print('One quadratic pair, bounded lengths')
    counts = Counter()
    table = []
    for A, row in first(counts):
        U = tuple(third(A, row))
        if U:
            counts['rows'] += 1
            counts['columns'] += len(U)
            L = set(columns(A, row, U))
            if L:
                table.append(((A, row), L))
    print('  lengths, indicators, third entries', sorted(counts.items()))
    print('  after matrix tests', len(table))
    assert (counts['pairs'], counts['lengths'], counts['second'], counts['rows'],
            counts['columns'], len(table)) == (411, 23871, 636, 262, 5196, 78)
    verify(table)


if __name__ == '__main__':
    run()
