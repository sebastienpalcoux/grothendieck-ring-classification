"""Quadratic case over Q(sqrt(5)), exactly two rational formal codegrees.

Parameters H=(h,a), I=(i,b) are the supplementary pairs. A spectrum is
(H,I,f,g,n,k), with D=k P_n. The input is the bounds and projection
identities proved in the paper. No prior tables of rings are used.
"""
from bisect import bisect_right
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import combinations_with_replacement as reps, product
from math import isqrt, lcm

from golden import (chars, choices, conj, data, degree, divides, dot, lengths,
                    LIMITS, mul, norm, pairs, pos, root, square_cost, tr, unit)
from pularge import gs, H3, nset, sg, sq, static
from pumoving import scalar
from sphgold import values

SC = 10**9


def below(z, e=Q(1, 100), N=4096):
    """Tests for w<=e, using the dimension and indicator differences at D."""
    H, f, g, A, B, q, b, _ = z
    v, d, _ = data(H)
    r = 1-Q(1, f)-Q(1, g)-v
    R = 8-Q(A*A, f)-B*B/g-square_cost(v, d, q, b)
    Z = 1-Q(A, f)-B/g-q
    if r-e > root((1-d*d)/5)+Q(2, N):
        return False
    for j, C in LIMITS:
        lim = root((C*C-(j*d+b)**2)/5)
        if H == H3 and j == 4:
            lim = min(lim, root(Q(4, 5)))
        if abs(j*r+Z) > lim+j*(e+Q(2, N))+root(R*(e+Q(4, N))):
            return False
    return True


def middle():
    V = list(scalar(4096, 300))
    S = sorted(set(z[:3] for z in V))
    W = [z for z in V if below(z)]
    print("Medium range, scalar records, triples, small mass", len(V), len(S), len(W))
    assert (len(V), len(S), len(W)) == (1880, 143, 8)
    for H, f, g, A, B, q, b, _ in W:
        if g == 5:
            assert H in ((1, 4), (2, 10))
        else:
            assert (H, f, A, q) == ((1, 4), 4, 2, Q(1, 2))
    Iset = []
    i = 1
    while True:
        a, b = chars(i)
        if a >= 10**6:
            assert not pos((10**6-3*unit(i)[0], -3*unit(i)[1]))
            break
        for k in range(max(3, a+1, b+1), 100*a):
            if i % 2 == 0 and k % 5:
                continue
            x, y = degree(i, k)
            if not pos((10**6-x, -y)):
                break
            if pos((x-4096, y)):
                Iset.append((i, k))
        i += 1
    print("  larger members above 4096", len(Iset))
    for H, f, g in S:
        for I in Iset:
            yield H, I, f, g


def low():
    Z = sorted((1-Q(1, f)-Q(1, g), f, g)
               for f in range(4, 2000) for g in gs(f, 1999)
               if (f == g or static(f, g)) and (f, g) not in ((4, 4), (6, 6)))
    lo = [int(s*SC) for s, _, _ in Z]

    def scaled(H):
        v, d, iv = data(H)
        return H, int(v*SC)+1, int(d*d*SC**2), int(iv*SC)+1

    P = sorted((scaled(z) for z in pairs(4096)), key=lambda t: t[-1], reverse=True)
    print("Small range, pairs and choices of f,g", len(P), len(Z))
    for j, (H, v, y, iv) in enumerate(P):
        for I, w, z, iw in P[j:]:
            if H == I == H3 or v+w+2*iw < SC//10 or y+z >= SC**2:
                continue
            mx = v+w+2*iw+isqrt((SC**2-y-z)//5)+1
            if mx < lo[0]:
                continue
            lower = bisect_right(lo, v+w-4)
            upper = bisect_right(lo, mx)
            for _, f, g in Z[lower:upper]:
                yield H, I, f, g


def moments(n, H, I, U, u, v, L):
    def coeff(t):
        x, y = 1, 1
        for _ in range(4):
            x, y = y, y*t-x
            yield y-1
    return all((U*a+u*b+v*c) % L == 0
               for a, b, c in zip(coeff(tr(n)), coeff(tr(H[0])), coeff(tr(I[0]))))


def spectra(src):
    counts = [0]*4
    for H, I, f, g in src:
        counts[0] += 1
        L = lcm(H[1], I[1], f, g)
        v = chars(H[0])[0]*(L//H[1])
        w = chars(I[0])[0]*(L//I[1])
        U = L-L//f-L//g-v-w
        if U <= 0:
            continue
        a = chars(H[0])[1]*(L//H[1])
        b = chars(I[0])[1]*(L//I[1])
        excess = a*a+b*b+5*U*U-L*L
        if excess > 20:
            continue
        counts[1] += 1
        # Allow either parity of n if any supplementary field is undecided.
        for n, k in nset(H, I, f, g, 1+int(H == I or f == g)):
            counts[2] += 1
            if not moments(n, H, I, U, v, w, L):
                continue
            if excess*k*k*(5 if n % 2 else 1) > 20*L*L:
                continue
            counts[3] += 1
            yield H, I, f, g, n, k
    print("  parameter lists, energy, indices, spectra", *counts)


def base(z):
    H, I, f, g, n, k = z
    L = lcm(H[1], I[1], f, g)
    U = chars(n)[0]*L//k
    return n, L, U


def scale(n):
    return 1 if n % 2 else 5


def coordinates(n, L, U):
    """One possible dimension (a+b phi) and its two integral coordinates y,x."""
    e = scale(n)
    a, b = unit(n)
    if e == 5:
        a, b = mul((a, b), (-1, 2))
    assert b == chars(n)[0] and b % U == 0
    D = degree(n, L*b//U)
    V = U*L
    M = isqrt(U*(L-U))
    for y in range(1, isqrt((V-1)//e)+1):
        j = b*y//U
        for x in range(-M+(M-a*y) % U, M+1, U):
            B = x*x+e*y*y
            if B >= V or B % U:
                continue
            d = ((x+a*y)//U, j)
            if 2*d[0]+j <= 0 or not pos((d[0]-1, j)):
                continue
            if divides(d, D):
                yield y, x, *d


def dimlists(z, O):
    """Join the three Gram sums on the first four and last three coordinates."""
    n, L, U = base(z)
    V = [(y*y, x*x, x*y) for y, x, _, _ in O]
    Y, X = U*L//scale(n), U*(L-U)
    assert Y*scale(n) == U*L
    M = defaultdict(list)
    for j, k, l in reps(range(len(V)), 3):
        y, x, t = [sum(r) for r in zip(V[j], V[k], V[l])]
        if y <= Y and x <= X and (Y-y)*(X-x) >= t*t:
            M[y, x, t].append((j, k, l))

    def rec(a, b, c, d, P):
        if len(P) == 4:
            for J in M.get((b, c, d), ()):
                if J[0] >= a:
                    yield tuple(O[i] for i in P+J)
            return
        for i in range(a, len(V)):
            y, x, t = V[i]
            if (7-len(P))*y > b:
                return
            if x <= c and (b-y)*(c-x) >= (d-t)**2:
                yield from rec(i, b-y, c-x, d-t, P+(i,))
    yield from rec(0, Y, X, 0, ())


def square_root(x):
    if x < 0:
        return None
    a = x.numerator*x.denominator
    i = isqrt(a)
    if a == i*i:
        return Q(i, x.denominator)


def static_data(z, m):
    """m=1 separate K factors, 2 real quartic, 3 imaginary quartic."""
    H, I, f, g, n, k = z
    cls = 5**((1+n+H[0]+I[0]) % 2)*f*g
    for t in ((1, 5, -4, -20) if f == g else (1,)):
        if f % abs(t) or (m == 1 and not sq(cls*abs(t))):
            continue
        if t == 1:
            for A, B in product(values(f), values(g)):
                if f == g and A > B:
                    continue
                if f == 4 and (A not in (0, 2) or (A == 2 and n % 3)):
                    continue
                if f % 4 == 2 and Q(A-1, f)+Q(B-1, g):
                    continue
                yield (t, A, B, 2*(Q(A*A, f*f)+Q(B*B, g*g)),
                       Q(A*A, f)+Q(B*B, g), Q(A, f)+Q(B, g))
        elif t < 0:
            for A in values(f):
                yield t, A, A, 4*Q(A*A, f*f), 2*Q(A*A, f)+2, Q(2*A, f)
        else:
            # Entries A +/- b sqrt(5). The sign is free to choose.
            for A in ([1] if f % 2 else range(-isqrt(4*f), isqrt(4*f)+1)):
                for b in ([0] if f % 2 else range(isqrt(4*f//5)+1)):
                    yield (t, A, (A, b), 4*Q(A*A, f*f),
                           2*Q(A*A+5*b*b, f), Q(2*A, f))


def first(z, m):
    H, I, f, g, n, k = z
    s, d, P = data((n, k))
    w, e, Q1 = data(I)
    v, u, _ = data(H)
    for t, A, B, M, c, T in static_data(z, m):
        if M > 1 or c > 8:
            continue
        for q, b, o, _ in choices(H, min(2, m)):
            R = 8-c-o-4*(m == 3)
            N = 1-M-q*q
            Y = 1-T-q
            if R < 0 or N < 0 or Y*Y > min((w+s)*R, 2*N):
                continue
            for j, C in LIMITS[::-1]:
                G = C*C-(j*u+b)**2
                if G < 0 or abs(j*(w+s)+Y) > root(2*G/5)+2*j*(P+Q1)+2*root(R*(P+Q1)):
                    break
            else:
                yield t, A, B, q, b, R, N, Y


def indicators(z, m):
    H, I, f, g, n, k = z
    s, d, P = data((n, k))
    w, e, _ = data(I)
    v, u, _ = data(H)
    for t, A, B, q, b, R, N, Y in first(z, m):
        for y, x, o, _ in choices(I, min(2, m)):
            if m > 1 and (q, b) != (y, x):
                continue
            a = Y-y
            if o > R or y*y+a*a > N:
                continue
            if abs(sg(n))*(a-s)+abs(sg(I[0]))*(y-w)+abs(sg(H[0]))*(q-v):
                continue
            r = sg(I[0])*(x+e)+sg(H[0])*(b+u)
            if r and not sg(n):
                continue
            G = []
            for j, C in LIMITS[::-1]:
                g0 = C*C-(j*u+b)**2-(j*e+x)**2
                if g0 < 0 or abs(j*s+a) > root(g0/5)+2*j*P+2*root((R-o)*P):
                    break
                G.append((j, g0))
            else:
                V = s*(R-o)-a*a
                h = square_root(20*V/(tr(n)+2))
                if h is None:
                    continue
                for d0 in sorted({d*a/s+h, d*a/s-h}):
                    if r+sg(n)*(d0+d) or any((j*d+d0)**2 > g0 for j, g0 in G):
                        continue
                    assert square_cost(s, d, a, d0) == R-o
                    if any(r0 % 2 for r0 in evaluation((n, k), a, d0)):
                        continue
                    yield t, A, B, q, b, y, x, a, d0


def evaluation(H, q, b):
    return mul((q/2+b/10, -b/5), degree(*H))


def signs(z, m, X, D):
    """Indicator vectors up to permutations of equal dimensions."""
    H, I, f, g, n, k = z
    u, A, B, q, b, y, x, a, d = X
    zeros = 4*(m == 3)+2*(u < 0)
    i, j = evaluation((n, k), a, d)
    V = [t[2:] for t in D]

    def rec(t, i, j, l, w):
        if l < 0 or 7-t < l:
            return
        if t == 7:
            if i == j == 0:
                yield w
            return
        for s in ([1, -1, 0] if l else [1, -1]):
            if t and V[t] == V[t-1] and s > w[-1]:
                continue
            yield from rec(t+1, i-s*V[t][0], j-s*V[t][1], l-(s == 0), w+(s,))
    assert i % 1 == j % 1 == 0
    yield from rec(0, int(i)-1, int(j), zeros, (1,))


def targets(z, m, E):
    """In each tuple: squared length, unit, indicator sum, previous dot."""
    H, I, f, g, n, k = z
    u, A, B, q, b, y, x, a, d = E

    def block(F, q, b, mult):
        h, l = F
        X, Y, Z = lengths(h, l)
        i, j = unit(-(h//2))
        r, s = mul(evaluation(F, q, b), (i, j))
        assert (mult*r) % 1 == (mult*s) % 1 == 0
        return ((mult*X, mult*i, int(mult*r), 0),
                (mult*Y, mult*j, int(mult*s), mult*Z))

    out = [('H', block(H, q, b, min(2, m)))]
    if m == 1:
        out.append(('I', block(I, y, x, 1)))
    if u == 1:
        out.extend([('A', ((f, 1, A, 0),)), ('B', ((g, 1, B, 0),))])
    else:
        assert u == 5 and f % 5 == 0
        out.append(('A', ((3*f//5, 1, A-B[1], 0), (2*f//5, 0, 2*B[1], -f//5))))
    return sorted(out, key=lambda a: max(z[0] for z in a[1]))


def frames(z, m, E, D, W):
    if E[0] < 0:
        # A single Gaussian pair of squared length eight would give 8=4a^2.
        assert E[0] == -4 and z[2] == 8 and m == 2
        return
    rows = [(1,)+tuple(x[2] for x in D), (0,)+tuple(x[3] for x in D), W]
    zeros = [i for i in range(8) if not W[i]]
    todo = [((c, j), v) for c, V in targets(z, m, E) for j, v in enumerate(V)]

    def start(t):
        V = list(zip(*rows))
        if any(sum(V[k] == V[r] for r in zeros) % 2 for k in zeros):
            return
        if t == len(todo):
            yield {key: row for (key, _), row in zip(todo, rows[3:])}
            return
        key, (X, u, l, h) = todo[t]
        T = [0, 0, l]+[0]*(len(rows)-3)
        if key[1]:
            T[-1] = h
        R = [u]
        # Squared lengths of tails in the previous rows for Cauchy pruning.
        lengths = [[dot(row[i:], row[i:]) for row in rows] for i in range(8)]

        def rec(i, x, b):
            if i == 8:
                if x == 0 and not any(b):
                    rows.append(tuple(R))
                    yield from start(t+1)
                    rows.pop()
                return
            if any(bb*bb > x*j for bb, j in zip(b, lengths[i])):
                return
            a = isqrt(x)
            lim = min(a, R[-1]) if i > 1 and V[i] == V[i-1] else a
            for w in range(-a, lim+1):
                R.append(w)
                yield from rec(i+1, x-w*w, [bb-w*v for bb, v in zip(b, V[i])])
                R.pop()

        if X >= u*u:
            yield from rec(1, X-u*u, [w-r*u for w, r in zip(T, V[0])])
    yield from start(0)


def cubic(z, E, D, B):
    """All characters are real and known. Return the first failed triple."""
    H, I, f, g, n, k = z
    assert E[0] in (1, 5)

    def row(C, j):
        return [mul(u, unit(j//2)) for u in zip(B[C, 0], B[C, 1])]

    X = [(1, 0)]+[t[2:] for t in D]
    F = [(degree(n, k), X), (degree(*H), row('H', H[0])),
         (degree(*I), row('I', I[0]))]
    if E[0] == 5:
        F.append(((f, 0), row('A', 0)))
    for i, j, l in reps(range(1, 8), 3):
        v = Q(0)
        if E[0] == 1:
            for name, length in [('A', f), ('B', g)]:
                p = B[name, 0]
                v += Q(p[i]*p[j]*p[l], length)
        for t, Y in F:
            x, y = mul(mul(Y[i], Y[j]), mul(Y[l], conj(t)))
            v += Q(2*x+y, norm(t))
        if v < 0 or v % 1:
            return i, j, l, v


def search(S):
    cnt = Counter()
    last = Counter()
    for z in S:
        O = list(coordinates(*base(z)))
        if not (any(r[1] < 0 for r in O) and any(r[1] > 0 for r in O)):
            continue
        cnt['both signs'] += 1
        rows = None
        for m in ((1, 2, 3) if z[0] == z[1] else (1,)):
            Y = list(indicators(z, m))
            if not Y:
                continue
            cnt['spectrum and type'] += 1
            cnt['indicators'] += len(Y)
            if rows is None:
                rows = list(dimlists(z, O))
                cnt['dimension lists'] += len(rows)
            for D in rows:
                for E in Y:
                    for W in signs(z, m, E, D):
                        cnt['signed lists'] += 1
                        for B in frames(z, m, E, D, W):
                            last[z, m, E[0]] += 1
                            if m > 1:
                                assert z == ((2, 15), (2, 15), 4, 20, 6, 60)
                                assert m == 2 and E[0] == 1
                                cnt['quartic'] += 1
                            else:
                                failure = cubic(z, E, D, B)
                                assert failure is not None
                                cnt['nonintegral' if failure[-1] % 1 else 'negative'] += 1
    print("  projections and rows", sorted(cnt.items()))
    print("  frames by spectrum, type and static discriminant")
    for key in sorted(last):
        print("   ", *key, last[key])
    return cnt


def run():
    S = list(spectra(low()))+list(spectra(middle()))
    assert len(S) == len(set(S)) == 1457
    cnt = search(S)
    assert cnt['quartic'] == 11 and cnt['nonintegral']+cnt['negative'] == 63


if __name__ == '__main__':
    run()
