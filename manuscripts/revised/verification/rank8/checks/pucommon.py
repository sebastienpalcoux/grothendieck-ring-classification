"""Two fours with a common Perron residue.

The first calculation completes the two pairs of columns on twist one.
Symmetric matrices in this program use (11,22,12), full matrices row order.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import combinations, product
from math import gcd, isqrt, lcm

from fourblocks import allowed
from puquadratic import dot, fundamental, fundamental_discriminant, info, orth, planes, sf, trseq


def psd(G):
    a, b, d = G
    return min(a, b) >= 0 and a*b >= d*d


def add(*X):
    return tuple(map(sum, zip(*X)))


def mul(k, X):
    return tuple(k*x for x in X)


def pair(x, y):
    return sum(u*v for u, v in zip(x, y))


def gram(x, y):
    return pair(x, x), pair(y, y), pair(x, y)


@cache
def second(h, s):
    Y = []
    for row in product(range(-1, 3), repeat=6):
        if sum(i*i for i in row) > 4:
            continue
        for b in (0, 1):
            y = row[:2]+(b, b)+row[2:]
            if pair(y, y) > 4 or (2 in y and y[s] != 2):
                continue
            if all(sum(t for t, r in zip(y, h) if r == i) == 2*(i == s)
                   for i in set(h)):
                Y.append(y)
    return Y


@cache
def outside(A, B, C):
    choices = [z for z in product(range(-2, 3), repeat=4)
               if z > (0, 0, 0, 0) and (z[0]-z[1]) % 2 == 0]

    def sub(i, r, M):
        if not any(r):
            yield tuple(M)
            return
        if not psd(r[:3]) or not psd(r[3:6]):
            return
        if any(r[t]*r[l] < x*x for (t, l), x in zip(
                [(0, 3), (0, 4), (1, 3), (1, 4)], r[6:])):
            return
        for j in range(i, len(choices)):
            z = choices[j]
            if any(x*x > r[t] for x, t in zip(z, [0, 1, 3, 4])):
                continue
            v, w, x, y = z
            g = (v*v, w*w, v*w, x*x, y*y, x*y, v*x, v*y, w*x, w*y)
            yield from sub(j, add(r, mul(-1, g)), M+[z])

    return tuple(sub(0, A+B+C, []))


def columns():
    result = set()
    for h, x, y, M in allowed():
        if h[2:4] != (0, 0) or (M == (0, 0, 0) and x[0] == 2):
            continue
        tail = list(zip(h[4:], x[4:], y[4:]))
        if tail != sorted(tail):
            continue
        G = x[0], y[1], x[1]
        for s, t in product(second(h, 0), second(h, 1)):
            if s[1] != t[0]:
                continue
            J = s[0], t[1], s[1]
            mixed = tuple(pair(i, j) for i in (x, y) for j in (s, t))
            C = add(mul(2, (x[0], y[0], x[1], y[1])), mul(-1, mixed))
            lim = isqrt(M[0]*M[1])
            for A in product(range(M[0]+1), range(M[1]+1), range(-lim, lim+1)):
                if not psd(A) or not psd(add(M, mul(-1, A))):
                    continue
                r = add(gram(x, y), A)
                f = add(r, mul(-2, G), mul(-2, J))
                B = add(f, mul(-1, gram(s, t)))
                if not psd(B) or not psd(add((4, 4, 0), mul(-1, f))):
                    continue
                if not psd(add(r, mul(-4, G))) or not psd(
                        add(mul(2, r), mul(-4, G), mul(-8, J))):
                    continue
                for D in outside(A, B, C):
                    rows = tuple(sorted(zip(x[4:], y[4:], s[4:], t[4:])))
                    result.add((G, J, (s[2], t[2]), rows, D))
    return result


def column_check():
    W = columns()
    assert len(W) == 8
    for G, J, b, rows, E in sorted(W):
        assert b == (0, 0)
        if G != (0, 2, 0):
            continue
        if J[0] == 1:
            assert J == (1, 2, 0) and not E and (0, 0, 1, 0) in rows
        else:
            assert J == (2, 2, 0)
            if (0, 2, 0, 0) in rows:
                assert E == ((2, 0, 0, 0),)
            else:
                assert E == ((1, -1, 0, 0), (1, 1, 0, 0))
    print("  completed column patterns, common case", len(W))


def cost(g, h, b, e):
    return Q(b*b, g)+Q(e*e, h)


def block(real=False):
    """Two supplementary static characters with the second four."""
    for g in range(8, 256, 8):
        R = isqrt(8*g)
        for b in range(-R+R % 2, R+1, 2):
            z = Q(1, 4)-Q(b-1, g)
            D = z.denominator
            cap = (8-2*z)//(z*z)
            for h in range((1+(g-1)//D)*D, cap+1, D):
                if ((h & -h) != (g & -g)
                        or (Q(1, 4)+Q(1, g)+Q(1, h)).denominator % 2 == 0):
                    continue
                e = 1+h*z.numerator//D
                if e % 2 or cost(g, h, b, e) > 8 or 2*(Q(b*b, g*g)+Q(e*e, h*h)) > 1:
                    continue
                if real and (e % 4 != 2 or b % 4 != 2):
                    continue
                yield g, h, b, e


def static_lists():
    for f, a in ((12, 6), (20, 5)):
        for g in range(12, 121, 16):
            if g > f:
                yield 1, (f, g, a, a), 2
    for p, q, b, e in block():
        for g, h in ((p, q), (q, p)):
            if g == 8 and h > 8:
                yield 4, (8, 8, 8, h), 3
            if (g & -g) == 8:
                yield 5, (g, h, 8, 8), 3
                if g == 24:
                    yield 5, (g, h, 8, 24), 3
    for g in range(12, 121, 16):
        yield 6, (g, g, 8, 8), 3


def static_units(L, U, v):
    for c in range(5, 1+max(16, 2*L*L//(U*U))):
        if not fundamental_discriminant(c):
            continue
        for n, T in trseq(c, (U**2*L**4+2*L**2)**2+2):
            if (T-2) % L or c*U**2*(T-2) > (T+2)*L**2:
                continue
            A, J, B, C = info(T, c)
            if C % U:
                continue
            k = C//U*L
            if k*k*B % c or ((k*k*B) & -(k*k*B)) != 1 << (2*v):
                continue
            yield c, n, T, k, A, B


def static():
    S = sorted(set(static_lists()))
    print("  static lists by line", sorted(Counter(z[0] for z in S).items()))
    for j, t, v in S:
        L = lcm(4, *t)
        U = L//2-sum(L//x for x in t)
        if U <= 0 or gcd(U, L//(L & -L)) != 1:
            continue
        for c, n, T, k, A, B in static_units(L, U, v):
            f, g, a, b = t
            d = sf(c*B*f*g*a*b)
            if d != 1:
                if j == 4 or a != b:
                    continue
                if d > a or (2*a) % d or (d == 2 and a < 8):
                    continue
            yield j, t, c, n, T, k, A, B, L, U


def single_block():
    """Last line with h outside the block of B (moving case)."""
    for g in range(12, 121, 16):
        b = 1+g//4
        for d in range(g+5, g*g+1):
            if g*g % d:
                continue
            h = d-g
            if h % 4 == 2:
                continue
            N = isqrt(8*h)
            for e in ((1,) if h % 2 else range(-N, N+1)):
                if h % 2 == 0 and (4+h-2*e) % 8:
                    continue
                if cost(g, h, b, e) > 8:
                    continue
                s = Q(1, 4)-Q(3, 2*g)-Q(1, 2*h)
                w = s+Q(2, g)
                q = 1-Q(3*b, 2*g)-Q(e, 2*h)
                p = Q(b, 2*g)-Q(e, 2*h)
                R = 8-cost(g, h, b, e)
                if s <= 0 or q*q/s+p*p/w > R:
                    continue
                if q*q+p*p+2*(Q(b*b, g*g)+Q(e*e, h*h)) <= 1:
                    yield g, h, b, e, s, w, q, p, R


def upper(x):
    return Q(isqrt((x*10**18)//1)+1, 10**9)


def large(N=10000):
    W = list(single_block())
    assert len(W) == 579
    for g, h, b, e, s, w, q, p, R in W:
        assert s >= Q(1, 12) and w >= Q(13, 60)
        for c in range(5, 41):
            if not fundamental_discriminant(c):
                continue
            if c*((s-Q(2, N))**2+(w-Q(2, N))**2) > 1:
                continue
            if c % 2 == 0:
                modes = [(2, t, 2) for t in (-1, 1)]
            else:
                u = -1 if c % 8 == 1 else 1
                modes = [(0, 1, 1), (2, u, 2), (4, u, 3)]
            for a, t, C in modes:
                lim = upper(Q(C*C, c))+2*a*upper(2)/N+2*upper(R/N)
                if (a*s+t*q)**2+(a*w+t*p)**2 > lim*lim:
                    break
            else:
                yield g, h, b, e, c


def initial():
    for f in range(12, 121, 8):
        for g in range(12, 121, 16):
            if g > f:
                yield 1, f, g, Q(1, 2)-Q(2, f)
    for g, h, b, e in block(real=True):
        for x, y in ((g, h), (h, g)):
            yield 5, x, y, None
            if (g*h) % (g+h) == 0:
                yield 6, x, y, Q(1, 4)+Q(1, 2*x)-Q(1, 2*y)
    for g, h, b, e, s, w, q, p, R in single_block():
        yield 6, g, h, w


def supplements():
    for j, g, h, w in sorted(set(initial())):
        x = Q(1, 2)-Q(1, g)-Q(1, h)
        if x <= 0 or (w and w >= x):
            continue
        for c in range(5, 1+max(16, 4//(x*x))):
            if not fundamental_discriminant(c):
                continue
            T1 = fundamental(c)
            if c*x*x > 2*Q(T1+2, T1-2):
                continue
            if sf(g*h) not in (1, info(T1, c)[2]):
                continue
            for m, T in trseq(c, 4999):
                A, J, B, C = info(T, c)
                if w:
                    if C % w.numerator:
                        continue
                    Z = [int(C/w)]
                else:
                    Z = range(1+C//x, 1+(10000*C)//T)
                for a in Z:
                    if a*T > 10000*C or B*a*a % c:
                        continue
                    val = (B*a*a) & -(B*a*a)
                    if j == 1 and val >= 16:
                        continue
                    if j == 5 and val != (g & -g)**2:
                        continue
                    if j == 6 and val <= max(g & -g, h & -h)**2:
                        continue
                    s = x-Q(C, a)
                    if m == 1 and c*(Q(C, a)**2*Q(T-2, T+2)+s*s*Q(T*T-4, T*T)) > 1:
                        continue
                    yield j, g, h, c, m, T, a


def moving():
    W = list(supplements())
    print("  supplementary pairs by line", sorted(Counter(z[0] for z in W).items()))
    for j, g, h, c, m, T, a in W:
        L = lcm(4, g, h, a)
        A, J, B, C = info(T, c)
        M = C*L//a
        U = L//2-L//g-L//h-M
        assert U > 0
        for n, Y in trseq(c, (U*U*L**4+2*L**2)**2+2):
            if n <= m:
                continue
            An, Jn, Bn, Cn = info(Y, c)
            if sf(g*h*B*Bn) != 1:
                continue
            k, r = divmod(Cn*L, U)
            if r or k % L or Bn*k*k % c:
                continue
            if Bn == 1 and (k//a) % B:
                continue
            if ((Bn*k*k) & -(Bn*k*k)) != (16 if j == 1 else (a & -a)**2*(B & -B)):
                continue
            if c*(Q(M*M*(T-2), T+2)+Q(U*U*(Y-2), Y+2)) > L*L:
                continue
            if any((U*(Y**i-2**i)+M*(T**i-2**i)) % L for i in range(1, 5)):
                continue
            yield j, g, h, c, m, T, a, n, Y, An, L, U


def same(i, j):
    return all((a-b) % 2 == 0 for a, b in zip(i, j))


def frames():
    D = list(planes(8, 198, 56, 10, 1))
    F = [(P, x, y) for P in D for x in orth(P, 4) for y in orth(P, 4)
         if not dot(x, y) and same([a[2]//2 for a in P], x)]
    assert (len(D), len(F)) == (45, 22)
    for P, x, y in F:
        G = [z for z in orth(P, 28) if not dot(z, x) and not dot(z, y)]
        for i, j in product(G, repeat=2):
            if same(i, x) and same(j, y) and not dot(i, j):
                yield P, (x, y, i, j)


def last(P, R):
    """The remaining projection has scale 56, with top left entry 14."""
    W = []
    for k in range(7):
        v, x, a, b = P[k]
        y = -x-sum(r[k]*56//dot(r, r) for r in R)
        z = 56-(x*x+v*v)//10-sum(r[k]**2*56//dot(r, r) for r in R)
        h = 14*z-y*y
        if h < 0 or isqrt(h)**2 != h or isqrt(h) % 14 or y % 14:
            return
        W.append((y//14, isqrt(h)//14))
    for s in product(*(sorted({b, -b}) for a, b in W)):
        r = tuple(a+x for x, (a, b) in zip(s, W))
        if any(dot(r, u) or dot(s, u) != 1 for u in R):
            continue
        if dot(r, r) != 2*(dot(s, s)-1) or dot(r, r) != 8 or dot(r, s) != 5:
            continue
        if any(dot(r, a) != i or dot(s, a) != 1
               for i, a in enumerate(([z[2]//2 for z in P], [z[3] for z in P]))):
            continue
        yield r, s


def cubic(P, R, H, i, j, k):
    """Unit coefficient for a triple of basis elements."""
    q = sum(Q(x[i]*x[j]*x[k], dot(x, x)) for x in R)
    for X, t, r in [(tuple((a//2, b) for v, x, a, b in P), 560, 392),
                    (tuple(zip(*H)), 16, 8)]:
        a, b = X[i]
        e, f = X[j]
        u, v = X[k]
        m, n = a*e+2*b*f, a*f+b*e
        w, z = m*u+2*n*v, m*v+n*u
        q += Q(2*(t*w-2*r*z), t*t-2*r*r)
    return q


def finish():
    F = list(frames())
    W = [(P, R, H) for P, R in F for H in last(P, R)]
    Z = [(P, R, H) for P, R, H in W if
         all(cubic(P, R, H, 0, 0, i) >= 0 for i in range(2))]
    print("  frames, character tables, two coefficient tests", len(F), len(W), len(Z))
    assert (len(F), len(W), len(Z)) == (6, 12, 2)
    for P, R, H in Z:
        assert P[0][2:] == (4, 1) and (H[0][0], H[1][0]) == (0, -1)
        assert sum(t[0] for t in R) == -4


def run():
    print("Two fours, common Perron residue")
    column_check()
    assert len(list(block())) == 620 and len(list(block(True))) == 320
    S = list(static())
    assert len(S) == 34
    Z = [(j, t, c, n, D) for j, t, c, n, T, k, A, B, L, U in S
         for D in planes(c, T, L, U, A)]
    C = Counter(z[:4] for z in Z)
    print("  static spectra and nonempty dimension lists", len(S), sorted(C.items()))
    assert C == {(6, (12, 12, 8, 8), 145, 1): 5, (6, (76, 76, 8, 8), 5, 9): 318}
    assert all(any(t[3] % 2 for t in D) for _, _, c, _, D in Z if c == 145)
    W = list(large())
    assert W == [(12, 12, 4, 4, 5), (12, 12, 4, 4, 8),
                 (12, 24, 4, 6, 5), (12, 24, 4, 10, 5),
                 (12, 24, 4, 10, 8), (12, 36, 4, 12, 5)]
    M = list(moving())
    print("  moving spectra", len(M))
    for j, g, h, c, m, T, a, n, Y, An, L, U in M:
        assert j == 6
        print("   ", g, h, c, m, a, n)
        if g == 76:
            assert h == 76 and a == 8
        elif (g, h, c, m, n) != (28, 28, 8, 1, 3):
            assert not list(planes(c, Y, L, U, An))
        else:
            assert (Y, L, U, An) == (198, 56, 10, 1)
    assert len(M) == 19
    finish()


if __name__ == "__main__":
    run()
