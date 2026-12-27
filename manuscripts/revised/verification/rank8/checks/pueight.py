"""Discriminant eight, two static codegrees. All comparisons are exact."""
from functools import cache
from fractions import Fraction as Q
from itertools import product
from math import isqrt, gcd, lcm
from collections import Counter

def sq(x):
    return isqrt(x) ** 2 == x

def v(j):
    return 2 if j % 2 else 1

@cache
def A(j):
    if j == 0:
        return (1, 0)
    a, b = A(j - 1)
    return ((2 * a + 2 * b) // (1 if j % 2 else 2), (a + 2 * b) // (1 if j % 2 else 2))

def C(i):
    return 2 * A(i)[0] // v(i)

def T(i):
    return C(i) ** 2 * v(i) - 2

def R(i):
    return Q(T(i) + 2, T(i) - 2)

def normval(z):
    j, k = z
    return k * k * v(j)

def K(i):
    return 4 // v(i)

@cache
def pair(z):
    j, k = z
    return (Q(C(j), k), Q(4 * A(j)[1], k * v(j)))

def stat(f, g):
    """Possible signed discriminants of the static algebra."""
    if f != g:
        for p in [3, 5]:
            if any((a % p == 0 and a % (p * p) != 0 for a in (f, g))):
                if (f + g) % (p * p):
                    return ()
        if not (sq(f * g) or sq(2 * f * g)):
            return ()
        return (1,)
    if f == 4:
        return ()
    if f % 3 == 0 and f % 9 or f % 5 == 0:
        return ()
    return (1,) if f != 8 else (1, 8, -4, -8)

@cache
def statics(B):
    return tuple(((f, g, d) for f in range(4, 10) for g in range(f, B + 1) if 8 * (1 - Q(1, f) - Q(1, g)) ** 2 <= Q(41, 8) for d in stat(f, g)))

def energy(z):
    w, d = pair(z)
    return d * d

def cost(z, q, b):
    w, d = pair(z)
    return (w * (2 * q * q + b * b) - 2 * q * b * d) / (2 * w * w - d * d)

@cache
def indicator(z, m=1):
    """Moving indicator data on one pair. m=2 for a quartic factor."""
    j, k = z
    w, d = pair(z)
    x, y = A(j)
    cap1 = isqrt(7 * (k * x // 2 - 1) * m * m)
    cap2 = isqrt(7 * k * x * m * m // 4)
    out = []
    for a in range(m - cap1 + (m - cap1 - m * k * x // 2) % 2, m + cap1 + 1, 2):
        for b in range(-cap2 + (cap2 - m * k * x // 4) % 2, cap2 + 1, 2):
            q = Q(2 * (x * a - 2 * y * b), m * k * v(j))
            r = Q(4 * (y * a - x * b), m * k * v(j))
            if m * q * q > 1 or m * (2 * d + abs(r)) ** 2 > 1:
                continue
            if j % 2 and k % 4 == 2 and (w != q):
                continue
            o = cost(z, q, r)
            if m * o <= 8:
                out.append((q, r, o))
    return tuple(out)

def vals(f):
    if f % 2:
        return (1,)
    k = isqrt(8 * f)
    return range(-k + k % 2, k + 1, 2)

@cache
def si(f, g, d):
    """Static indicator data and remaining cost, before quartic adjustment."""
    out = []
    Z = 8 - 2 * (d < 0)
    if d == 1:
        for a, b in product(vals(f), vals(g)):
            q = Q(a, f) + Q(b, g)
            m = 2 * (Q(a * a, f * f) + Q(b * b, g * g))
            R = Z - Q(a * a, f) - Q(b * b, g)
            if R >= 0 and m <= 1:
                out.append((q, m, R, a, b))
    elif d < 0:
        for a in vals(f):
            if abs(2 * a) <= f and 2 * a * a <= Z * f:
                out.append((Q(2 * a, f), Q(4 * a * a, f * f), Z - Q(2 * a * a, f), a, a))
    elif d == 8:
        assert f == 8
        for a, b in product(vals(8), range(-4, 5, 2)):
            if abs(2 * a) <= f and 2 * (a * a + 2 * b * b) <= 8 * f and (Q(2 * b, 8) ** 2 <= Q(1, 4)):
                out.append((Q(2 * a, f), Q(4 * a * a, f * f), Z - Q(2 * (a * a + 2 * b * b), f), a, (a, b)))
    return out

def loptions(h, i):
    """1 for separate K rows, 2 and 3 for real and imaginary quartic."""
    if h != i:
        return [1]
    return [1, 2, 3]

def dD(n, h, i, f, g, d, L):
    c = 2 * v(n) * v(h[0]) * v(i[0]) * f * g * abs(d)
    if L == 1:
        return sq(c) and d != -4
    return sq(c) or sq(2 * c)

def cap():
    for h in [1, 2]:
        for k in range(K(h), 83 * C(h) + 1, K(h)):
            H = (h, k)
            w, d = pair(H)
            if d >= Q(1, 2):
                continue
            if h == 1 and k == 4:
                continue
            if 2 * (Q(5, 8) - w) ** 2 > (R(1) + R(2)) * (Q(1, 4) - d * d):
                break
            yield H

def boundfirst(low=3):
    for H in cap():
        w, d = pair(H)
        for f, g, t in statics(50):
            r = 1 - Q(1, f) - Q(1, g) - w
            if 2 * r * r > (R(low) + R(low + 1)) * (Q(1, 4) - d * d):
                continue
            yield (H, f, g, t, r)

def longer(x, a, b):
    """Exact test x > sqrt(a) + sqrt(b)."""
    if min(a, b) < 0:
        return True
    z = x * x - a - b
    return x > 0 and z > 0 and (z * z > 4 * a * b)

def limit(low=8):
    inv = Q(1, 2 * T(low))
    for H, f, g, t, r in boundfirst(low):
        w, d = pair(H)
        for (q, b, o), (z, m, J, l, u) in product(indicator(H), si(f, g, t)):
            U = J - o
            Y = 1 - q - z
            if U * r < Y * Y or m + q * q + Y * Y / 2 > 1:
                continue
            for sgn in [1, -1]:
                L = 2 * r + sgn * Y
                G = 1 - (2 * d + sgn * b) ** 2
                if longer(L - 8 * inv, G, 8 * U * inv):
                    break
            else:
                yield (H, f, g, t, r, q, b, l, u, Y)

def specs(i, B=100):
    """H,I,f,g,static discriminant,algebra type,parity of n,s,L,U."""
    for H in cap():
        h, a = H
        if h > i:
            continue
        w, d = pair(H)
        for f, g, t in statics(60 if i > 1 else B):
            r = 1 - Q(1, f) - Q(1, g) - w
            if 2 * r * r > (R(i) + R(i + 1)) * (Q(1, 4) - d * d):
                continue
            p, denr = (r.numerator, r.denominator)
            x, y, z = (2 / R(i + 1), 2 / R(i), Q(1, 4) - d * d)
            den = lcm(x.denominator, y.denominator, z.denominator)
            X, Y, Z = [int(num * den) for num in (x, y, z)]
            c = C(i) * denr
            for b in range(K(i), C(i) * 83 + 1, K(i)):
                if i == h and b < a:
                    continue
                if p * b <= c or X * (p * b - c) ** 2 + Y * c * c > Z * (denr * b) ** 2:
                    continue
                I = (i, b)
                v0, d0 = pair(I)
                s = r - v0
                if s <= 0 or 2 * s * s / R(i + 1) + d0 * d0 + d * d > Q(1, 4):
                    continue
                L = lcm(a, b, f, g)
                U = int(L * s)
                if U % 4 == 0:
                    continue
                if 2 * s * s + d0 * d0 + d * d > Q(1, 4) + Q(8, L * L):
                    continue
                for l in loptions(H, I):
                    for j in [0, 1]:
                        if not dD(j, H, I, f, g, t, l):
                            continue
                        if a and h % 2 and (not j) and (L // a % 2 == 1) and (U % 2 == 0):
                            continue
                        if b and i % 2 and (not j) and (L // b % 2 == 1) and (U % 2 == 0):
                            continue
                        yield (H, I, f, g, t, l, j, s, L, U)

@cache
def factors(n):
    out = []
    p = 2
    while p * p <= n:
        if not n % p:
            h = 1
            while not n % p:
                h *= p
                n //= p
            out.append((p, h))
        p = 3 if p == 2 else p + 2
    if n > 1:
        out.append((n, n))
    return dict(out)

def tmod(n, d):
    x, y = (1, 0)
    for b in bin(n)[2:]:
        x, y = ((x * x + 2 * y * y) % d, 2 * x * y % d)
        if b == '1':
            x, y = ((3 * x + 4 * y) % d, (2 * x + 3 * y) % d)
    return 2 * x % d

@cache
def period(p, d):
    m = (p - 1 if p % 8 in (1, 7) else p + 1) * (d // p)
    if p == 2:
        return d
    for f in factors(m):
        while m % f == 0 and tmod(m // f, d * d) == 2:
            m //= f
    return m

def agree(H):
    P = [(0, 1)]
    for m, a in sorted(H, key=lambda z: len(z[1])):
        L = []
        for x, b in P:
            g = gcd(b, m)
            r = m // g
            u = pow(b // g, -1, r)
            for y in a:
                if (y - x) % g == 0:
                    L.append((x + (y - x) // g * u % r * b, b * r))
        if not L:
            return ()
        P = L
    return tuple(P)

@cache
def lookup(d, m, t):
    L = []
    x, y = (2, 6)
    for i in range(m):
        if x % d == t:
            L.append(i)
        x, y = (y, (6 * y - x) % d)
    return tuple(L)

def prog(Y):
    """Progressions of n obeying the divisibility and unit-moment tests."""
    H, I, f, g, t, l, j, s, L, U = Y
    h, a = H
    i, b = I
    K1 = [(2, [j])]
    F = factors(U)
    for p, d in F.items():
        if p == 2:
            continue
        m = period(p, d)
        if m % 2 or tmod(m // 2, d) != d - 2:
            return ()
        K1.append((m, [m // 2]))
    J = agree(K1)
    if not J:
        return ()
    const = [int(L * pair(z)[0]) for z in [H, I]]

    def tau(x):

        def P(l):
            a, b = (1, 1)
            for j in range(5):
                a, b = (b, (b * l - a) % L)
                yield b
        p0, p1, p2 = (P(x), P(T(h)), P(T(i)))
        return all(((U * a + const[0] * b + const[1] * c + L // f + L // g) % L == 0 for a, b, c in zip(p0, p1, p2)))
    y = 2 * U - const[0] * (T(h) - 2) - const[1] * (T(i) - 2)
    d = gcd(U, L)
    if y % d:
        return ()
    x = y // d * pow(U // d, -1, L // d) % (L // d)
    if not tau(x):
        return ()
    for p, d in factors(L // d).items():
        m = period(p, d)
        vals = lookup(d, m, x % d)
        if not vals:
            return ()
        K1.append((m, vals))
    return agree(K1)

def minp(P, n):
    return min((x + m * ((n - x) // m + 1) for x, m in P))

def smallopts(Y, P, cut=24):
    """Test without fixing the second supplementary indicator."""
    H, I, f, g, t, l, j, s, L, U = Y
    n = minp(P, I[0])
    n = min(cut, n)
    Dp = s / T(n)
    if 2 * s * s / R(n) + energy(H) + energy(I) > Q(1, 4):
        return
    r = s + pair(I)[0]
    w, d = pair(H)
    W, X = pair(I)
    inv = Dp + W / T(I[0])
    for (q, b, o), (z, m, J, ll, u) in product(indicator(H, min(l, 2)), si(f, g, t)):
        U = J - o - 4 * (l == 3)
        Y = 1 - q - z
        if U * r < Y * Y or m + q * q + Y * Y / 2 > 1:
            continue
        for sgn in [1, -1]:
            G = 1 - (2 * d + sgn * b) ** 2
            if longer(2 * r + sgn * Y - 4 * inv, G, 4 * U * inv):
                break
        else:
            yield (q, b, U, m, ll, u, Y)

def pre(S):
    return [(y, P, t) for y, P in S for t in smallopts(y, P)]

@cache
def sqr(x):
    return x >= 0 and sq(x.numerator * x.denominator)

def total(Y, P, nmin=0):
    """Second supplementary pair, energy and exact square class of variance."""
    H, I, f, g, t, l, j, s, L, U = Y
    n = minp(P, max(nmin, I[0]))
    n = min(24, n)
    if 2 * s * s / R(n) + energy(H) + energy(I) > Q(1, 4):
        return
    t0 = 1 / R(n)
    for q, b, U, m, ll, u, Y1 in smallopts(Y, P):
        for a, c, r0 in indicator(I, min(l, 2)):
            if l > 1 and (q, b) != (a, c):
                continue
            r = U - r0
            y = Y1 - a
            V = s * r - y * y
            if V < 0 or m + q * q + a * a + y * y > 1 or (not sqr(V * 2 * v(j))):
                continue
            for sgn in [1, -1]:
                G = 1 - (2 * pair(H)[1] + sgn * b) ** 2 - (2 * pair(I)[1] + sgn * c) ** 2
                if longer(abs(2 * s + sgn * y), G / (2 * t0), 4 * V / ((T(n) + 2) * t0)):
                    break
            else:
                yield (q, b, a, c, ll, u, y, r, V)

def get(S, nmin=0):
    return [(y, P, z) for y, P in S if y[1][0] < 4 for z in total(y, P, nmin)]

@cache
def dimopts(n, L, U):
    """Dimension coordinates (t_i, u_i, a_i, b_i) using the rational projection."""
    v0 = 2 if n % 2 == 0 else 1
    a, b = (0, 1) if v0 == 2 else (1, 0)
    for j in range(n):
        a, b = (a + 2 * b, a + b)
    K = L * C(n) // U
    D, E = [x * K for x in A(n)]
    M = isqrt(U * (L - U))
    out = []
    for y in range(1, isqrt(U * L // v0) + 1):
        if b * y % U:
            continue
        for x in range(-M + (M - y * a) % U, M + 1, U):
            j = (x + y * a) // U
            k = y * b // U
            if j <= 0:
                continue
            t = 2 * k * k - j * j
            if (D * j - 2 * E * k) % t or (D * k - E * j) % t:
                continue
            B0 = x * x + v0 * y * y
            if B0 >= U * L or B0 % U:
                continue
            out.append((y, x, j, k))
    return tuple(out)

@cache
def dims(n, L, U):
    """Unordered seven-tuples with the three prescribed Gram entries."""
    z = dimopts(n, L, U)
    v0 = 2 if n % 2 == 0 else 1
    if not z:
        return []

    def rec(p, n, x, y, t):
        if n == 0:
            if not (x or y or t):
                yield ()
            return
        if t * t > x * y:
            return
        for i in range(p, len(z)):
            b, a, _, _ = z[i]
            if n * b * b > x:
                return
            if a * a > y:
                continue
            if n == 1 and (t != a * b or x != b * b or y != a * a):
                continue
            for w in rec(i, n - 1, x - b * b, y - a * a, t - b * a):
                yield ((z[i],) + w)
    return tuple(rec(0, 7, U * L // v0, U * (L - U), 0))

def nrange(y, P):
    H, I, f, g, t, l, j, s, L, U = y
    n = I[0] + 1
    while T(n) <= (L ** 4 * U ** 2 + 2 * L ** 2) ** 2 + 2:
        if any(((n - x) % m == 0 for x, m in P)):
            yield n
        n += 1

def driver(S):
    for y, P in sorted(set(((y, P) for y, P, z in get(S)))):
        for n in nrange(y, P):
            Z = dims(n, *y[-2:])
            if Z:
                yield (y, P, n, Z)

def dot(a, b):
    return sum((x * y for x, y in zip(a, b)))

@cache
def vec(n, x):
    if n == 1:
        return tuple(set([(z,) for z in (isqrt(x), -isqrt(x))])) if sq(x) else ()
    return tuple(((a,) + y for a in range(-isqrt(x), isqrt(x) + 1) for y in vec(n - 1, x - a * a)))

def short(z, k, t=1):
    assert t in (0, 1, 2)
    for w in vec(7, k - t * t):
        if dot(w, [q[2] for q in z]) + t == 0 and (not dot(w, [q[3] for q in z])):
            yield ((t,) + w)

def rows(z, y):
    H, I, f, g, t, l, j, s, K, u = y
    r = [()] if t != 1 else [(x,) for x in short(z, f)]
    if t == 1 and g < 25:
        b = list(short(z, g))
        r = [(a, x) for a, in r for x in b if not dot(a, x)]
    for j, k in [H, I]:
        if l != 1 or j != 1:
            continue
        b = [(p, q) for p in short(z, k) for q in short(z, k // 2, 0) if dot(p, q) == k // 2]
        r = [v + (p, q) for v in r for p, q in b if all((dot(a, c) == 0 for a in v for c in (p, q)))]
    return r

def lookupfull(z, y):
    """Small integral row vectors, or coefficient vectors of a sum of rows."""
    H, I, f, g, t, l, j, s, K, u = y
    r = rows(z, y)
    if t != 1:
        b = [(p, q) for p in short(z, 4) for q in short(z, 2, 0) if not dot(p, q)]
        assert t in (8, -8)
        r = [v + (p, q) for v in r for p, q in b if all((dot(a, c) == 0 for a in v for c in (p, q)))]
    if l > 1:
        k = H[1]
        b = [(p, q) for p in short(z, 2 * k, 2) for q in short(z, k, 0) if dot(p, q) == k]
        r = [v + (p, q) for v in r for p, q in b if all((dot(a, c) == 0 for a in v for c in (p, q)))]
    if l == 3:
        r = [v for v in r if sum((x // 2 for x in Counter(zip(z, *[a[1:] for a in v])).values())) >= 2]
    return r

def coordok(z, y, r):
    """Use the unit coefficient, recovering the larger static row if necessary."""
    H, I, f, g, t, l, j, s, K, u = y
    out = []
    for idx, c in enumerate(zip(*r)):
        b = Q(z[idx - 1][1], K) if idx else s - 1
        if t == 1:
            b += Q(c[0], f)
            if g < 25:
                b += Q(c[1], g)
            c = c[2 if g < 25 else 1:]
        else:
            b += Q(2 * c[-2], f)
            c = c[:-2]
        for h in [H, I][:1 if l > 1 else 2]:
            assert h[0] == 1
            b += Q(2 * (c[0] - c[1]), h[1])
            c = c[2:]
        assert not c
        if g < 25 and b:
            return False
        out.append(-b * g)
    return g < 25 or (all((x.denominator == 1 for x in out)) and dot(out, out) == g)

def cube(z, y, r):
    """Unit coefficient of X^3 at the first nonidentity basis element."""
    H, I, f, g, t, l, j, s, K, u = y
    assert l == 1 and g < 25 and (H[0] == I[0] == 1)

    def term(a, b, j, k):
        x, y = A(j)
        p, q = (a ** 3 + 6 * a * b * b, 3 * a * a * b + 2 * b ** 3)
        return Q(2 * (x * p - 2 * y * q), k * v(j))
    x = term(*z[0][2:], 2, C(2) / s)
    if t == 1:
        x += Q(r[0][1] ** 3, f) + Q(r[1][1] ** 3, g)
        r = r[2:]
    else:
        a, b = (r[-2][1], r[-1][1])
        x += Q(2 * (a ** 3 + (6 if t == 8 else -6) * a * b * b), f)
        r = r[:-2]
    for u in [H, I]:
        x += term(r[0][1], r[1][1], *u)
        r = r[2:]
    return x

def ginfty(B=2000):
    """Use a common rational error on the unbounded g interval."""
    pairs = [(a, b) for a in range(6, 168, 2) for b in range(a, 168, 2) if Q(4, a * a) + Q(4, b * b) + 2 * (Q(749, 1000) - Q(2, a) - Q(2, b)) ** 2 <= Q(1, 4) + Q(8, 10 ** 6)]
    assert pairs == [(6, 6), (6, 8), (6, 10), (8, 8)]
    for a, b in pairs:
        H, I = ((1, a), (1, b))
        v, d = pair(H)
        w, h = pair(I)
        s = Q(3, 4) - v - w
        for l in loptions(H, I):
            for (q, r, x), (k, j, y), A0 in product(indicator(H, min(l, 2)), indicator(I, min(l, 2)), vals(4)):
                if l > 1 and (q, r) != (k, j):
                    continue
                U = 8 - 4 * (l == 3) - x - y - Q(A0 * A0, 4)
                if U < 0:
                    continue
                Y = 1 - q - k - Q(A0, 4)
                err = Q(1, 15)
                h0 = max(0, abs(Y) - err)
                if U * s < h0 * h0 or q * q + k * k + Q(A0 * A0, 8) + h0 * h0 > 1:
                    continue
                for sig in [1, -1]:
                    G = 1 - (2 * d + sig * r) ** 2 - (2 * h + sig * j) ** 2
                    if G < 0 or 2 * max(0, abs(2 * s + sig * Y) - err - Q(17, 1000)) ** 2 > G:
                        break
                else:
                    yield (a, b, l, q, r, k, j, A0, Y, U)

def run():
    big = list(ginfty())
    assert len(big) == 10
    for a, b, l, q, r, u, j, k, Y, R0 in big:
        assert r == j == 0 and (a, b, k) in ((8, 8, 0), (6, 10, 2), (8, 8, 2))
        if k == 0:
            assert q + u == 1 and q in (0, Q(1, 2), 1)
    high = list(limit(8))
    assert len(high) == 8
    tail = set()
    for (h, a), f, g, t, r, q, b, ll, u, Y in high:
        assert (h, f, t, b) == (1, 4, 1, 0)
        tail.add((a, g, q, ll, u))
    print('Three pairs at eight, high static and high index', len(big), len(high))
    S = []
    for i in range(1, 8):
        W = list(specs(i, 1999))
        M = [(y, P) for y in W if (P := prog(y))]
        if i >= 4:
            remaining = pre(M)
            for (H, I, f, g, t, l, j, s, L, U), P, (q, b, R0, m, ll, u, Y) in remaining:
                assert (f, H[0], t, l, b) == (4, 1, 1, 1, 0)
                tail.add((H[1], g, q, ll, u))
        else:
            S += M
            remaining = get(M)
        print('  i, raw, progressions, indicators', i, len(W), len(M), len(remaining))
    assert tail == {(6, 8, Q(1, 3), 2, 0), (6, 8, Q(1, 3), 2, 2), (6, 8, Q(1, 3), 0, 4), (6, 9, Q(1, 3), 2, 1), (8, 8, 0, 2, 4), (8, 8, Q(1, 2), 0, 4), (8, 8, Q(1, 2), 2, 0), (8, 8, 1, 0, 0), (10, 8, Q(1, 5), 2, 2), (12, 8, 0, 2, 4)}
    records = {(y, P) for y, P, z in get(S)}
    N = sum((len(list(nrange(y, P))) for y, P in records))
    print('  finite spectra before and after bounding n', len(records), N)
    count = [0, 0, 0, 0, 0]
    values = Counter()
    unique = set()
    counts = Counter()
    for y, P, n, Z in driver(S):
        H, I, f, g, t, l, j, s, K, u = y
        assert H[0] == 1 and I[0] in (1, 3) and (t == 1 or (t in (8, -8) and f == g == 8))
        if l > 1:
            assert H == I and t == 1
        counts[local_end(y,n,Z)] += len(Z)
        count[0] += 1
        for z in Z:
            count[1] += 1
            unique.add((n, z))
            for r in lookupfull(z, y):
                count[2] += 1
                if coordok(z, y, r):
                    count[3] += 1
                    if l == 2:
                        # Relative trace from the real quartic of conductor 16
                        # lies in 2 Z[sqrt(2)]. Each remaining q fails this.
                        assert (H, f, g, n) == ((1, 8), 4, 72, 4)
                        assert any(a % 2 for a in r[-1])
                        continue
                    count[4] += 1
                    assert n == 2 and H == (1, 6) and (I == (1, 12))
                    w = cube(z, y, r)
                    values[w] += 1
                    assert w.denominator != 1
    print('  spectra, lists, rows, unit equations, relative traces', *count)
    print('  distinct coordinate lists', len(unique))
    print('  first cube', *(str(k) + ' (' + str(v) + ')' for k, v in sorted(values.items())))
    assert count == [12, 72, 398, 398, 392]
    assert counts=={(2,24):3,(2,48):1,(3,120):6,(3,210):7,
                    (4,144):42,(6,800):6,(6,1008):7}

def local_end(y,n,Z):
    """Local obstructions before constructing any simultaneous character table."""
    H,I,f,g,t,l,j,s,L,U=y
    k,rem=divmod(C(n)*L,U)
    assert not rem and j==n%2
    if k in (144,800,1008):
        data=list(total(y,prog(y)))
        assert data and all(A in (0,2) and B%4==0 for _,_,_,_,A,B,*rest in data)
    for z in Z:
        p=(1,)+tuple(r for h,u,r,d in z)
        q=(0,)+tuple(d for h,u,r,d in z)
        assert min(q[1:])>0 and dot(q,q)*4==k*A(n)[0]
        if n==2:
            assert H==(1,6) and I==(1,12) and k in (24,48)
            assert dot(q,q)<7*9
        elif n==3:
            assert H==I==(1,6) and t==1
            if k==120:
                assert (f,g)==(5,20)
            else:
                assert k==210 and f==g==7
                assert any((r+u*d)%7 in (3,4) for r,d in zip(p,q) for u in (3,-3))
        elif n==4:
            assert k==144 and H==I==(1,8) and (f,g)==(4,72)
            assert any(d%3 for d in q)
        elif (n,k)==(6,800):
            assert H==I==(1,8) and (f,g)==(4,400)
            if all(d%5==0 for d in q):
                x=tuple((r+12)%25-12 for r in p)
                assert sorted(abs(r) for r in x)==[0,1,1,5,5,5,7,7]
                assert dot(x,x)==175 and dot(x,x)+25*(25-14)>400
        else:
            assert (n,k)==(6,1008) and H==(1,8) and I==(3,56) and (f,g)==(4,8)
            assert sum(r%2 for r in p)==4
            # Integral rows, prescribed parity and unit entry, squared length 4 or 8.
            rows=[(1,)]
            for r in p[1:]:
                rows=[w+(a,) for w in rows for a in range(r%2-2,3,2)
                      if dot(w,w)+a*a<=8]
            options=[v for v in rows if dot(p,v)==dot(q,v)==0]
            assert len(options)<=2 and all(dot(v,v)==8 for v in options)
            if len(options)==2:
                assert dot(*options)==4
    return n,k

if __name__ == '__main__':
    run()
