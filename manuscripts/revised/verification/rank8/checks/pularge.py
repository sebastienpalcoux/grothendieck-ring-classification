"""Rational codegrees for three moving pairs over Q(sqrt(5)).
Integer arithmetic, rational square-root enclosures and a signed frame test.
"""
from golden import pairs, data, choices, root, tr, chars, dot, unit, lengths, mul, degree, LIMITS
from fractions import Fraction as Q
from functools import cache
from itertools import product, combinations_with_replacement
from collections import Counter
from math import isqrt, lcm
from sphgold import values

def sq(n):
    return isqrt(n) ** 2 == n

def sg(j):
    return (0, 1, -1)[j % 3]

def lossh(H, f, cut=2000, cutg=2000):
    """One supplementary codegree is at least 2000."""
    w, d, _ = data(H)
    O = [(Q(l, f), Q(l * l, f), 2 * Q(l * l, f * f), l) for l in values(f)]
    x = 1 - Q(1, f)
    e = Q(1, cutg)
    r = x - w
    p = min(Q(2, cut), r * 2 / 3)
    if r - e > 2 * p + root(2 * (1 - d * d) / 5):
        return
    for q, b, c, _ in choices(H):
        for z, o, m, ll in O:
            R = 8 - c - o
            Y = 1 - z - q
            if R < 0 or q * q + m > 1:
                continue
            err = root(R * e)
            if max(0, abs(Y) - err) ** 2 > min(R * r, 2 * (1 - q * q - m)):
                continue
            for h, C in LIMITS[::-1]:
                G = C * C - (h * d + b) ** 2
                if G < 0 or abs(h * r + Y) > root(2 * G / 5) + 2 * h * p + h * e + root(R * (4 * p + e)):
                    break
            else:
                yield (q, b, ll, z)

def dyn(H, I, q, b, q1, b1):
    v, d, _ = data(H)
    w, p, _ = data(I)
    s, t = (sg(H[0]), sg(I[0]))
    return (abs(s) * (q - v) + abs(t) * (q1 - w), s * (b + d) + t * (b1 + p))

def fl(v):
    """Successive integral rows. The input tuples specify norm squared, unit, dot with previous row, sum."""
    rows = []

    def dfs(t):
        if t == len(v):
            yield tuple(rows)
            return
        length, J, B, z = v[t]
        before = [(0,)] * 8 if not rows else list(zip(*rows))
        N = [J]

        def rec(i, r, s, d):
            if s * s > (8 - i) * r:
                return
            if any((dot(row[i:], row[i:]) * r < e * e for row, e in zip(rows, d))):
                return
            if i == 8:
                if r == s == 0 and (not any(d)):
                    rows.append(tuple(N))
                    yield from dfs(t + 1)
                    rows.pop()
                return
            x = isqrt(r)
            for l in range(-x, min(x, N[-1] if i > 1 and before[i] == before[i - 1] else x) + 1):
                N.append(l)
                yield from rec(i + 1, r - l * l, s - l, [e - l * row[i] for row, e in zip(rows, d)])
                N.pop()
        if length >= J * J:
            yield from rec(1, length - J * J, z - J, [(B if a == t - 1 else 0) - row[0] * J for a, row in enumerate(rows)])
    yield from dfs(0)

def par(H, m=1):
    j, k = H
    a, b = unit(-(j // 2))
    l, r, h = lengths(j, k)
    return [(l, a, 0), (r, b, h)]

def fr(H, I, f, q, b, t, e, A, Y):
    v = []
    for J, x, p in ((H, q, b), (I, t, e)):
        i, j = mul(mul((x / 2 + p / 10, -p / 5), degree(*J)), unit(-(J[0] // 2)))
        assert i.denominator == j.denominator == 1
        v.extend([r + (int(u),) for r, u in zip(par(J), (i, j))])
    if max(I[1], H[1]) > f:
        v.insert(2, (f, 1, 0, A))
    else:
        v.append((f, 1, 0, A))
    return v

def cases(B=2000):
    for H in pairs(2000):
        if data(H)[0] < Q(4, 25):
            continue
        for f in range(4, 17):
            for t in lossh(H, f, 2000, B):
                yield (H, f, t)

@cache
def smallset():
    return sorted([z for z in pairs(2000) if data(z)[0] >= Q(1, 20)], key=lambda z: -data(z)[0])
H3 = (1, 3)

def pairgen(B=2000):
    S = smallset()
    for H, I in combinations_with_replacement(S, 2):
        if H == I == H3:
            continue
        if I == H3:
            H, I = (I, H)
        v, d, _ = data(H)
        w, p, _ = data(I)
        if d * d + p * p > 1:
            continue
        for f in range(4, 201 if H == H3 else 61):
            r = 1 - Q(1, f) - v - w
            if r <= 0:
                continue
            s = max(0, r - Q(1, B))
            if 5 * max(0, s - Q(1, B)) ** 2 + d * d + p * p > 1:
                break
            yield (H, I, f)

@cache
def chdb(H, m):
    v, d, _ = data(H)
    O = []
    for q, b, c, _ in choices(H, m):
        if c > 8:
            continue
        L = [(h * d + b) ** 2 for h, C in LIMITS[::-1]]
        M = [int(q * q * 10 ** 6), int(c * 10 ** 6)] + [int(r * 10 ** 6) for r in L]
        O.append((q, b, c, tuple(L), tuple(M)))
    return O

def ff4(H, I, f, B):
    """Test indicators with g >= B. The tuple M only discards via lower bounds."""
    v, d, _ = data(H)
    w, p, _ = data(I)
    r = 1 - Q(1, f) - v - w
    L = Q(1, B)
    iv = min(Q(1, 2 * B), Q(2, B ** 2) / (r - L)) if r > L else Q(1, 2 * B)
    LA = [(x, Q(x, f), Q(x * x, f), 2 * Q(x * x, f * f)) for x in values(f) if 2 * x * x <= f * f]
    for m in (1, 2) if H == I else (1,):
        for (q, b, c, P, M), (t, e, a, O, W) in product(chdb(H, m), chdb(I, m)):
            if m == 2 and (q, b) != (t, e):
                continue
            if any((x + y > z for x, y, z in zip(M, W, (1000000, 8000000, 9000000, 4000000, 1000000)))):
                continue
            if q * q + t * t > 1 or c + a > 8:
                continue
            G = [(C * C - x - y) / 5 for x, y, (h, C) in zip(P, O, LIMITS[::-1])]
            if min(G) < 0:
                continue
            if H == H3:
                G[0] = min(G[0], Q(4, 5))
            U = 1 - q * q - t * t
            V = 8 - c - a
            for A, z, c0, w0 in LA:
                N = U - w0
                R = V - c0
                if N < 0 or R < 0:
                    continue
                Y = 1 - q - t - z
                if max(0, abs(Y) - root(R * L)) ** 2 > min(R * r, N):
                    continue
                if any((abs(h * r + Y) > root(X) + 2 * h * iv + h * L + root(R * (4 * iv + L)) for X, (h, C) in zip(G, LIMITS[::-1]))):
                    continue
                delta, eta = dyn(H, I, q, b, t, e)
                if delta == eta == 0:
                    if sum([H[1] % 2 == 0 and H[0] % 3 != 0, I[1] % 2 == 0 and I[0] % 3 != 0]) != 1:
                        yield (q, b, t, e, A, Y, m)
                        continue
                if f == 4 and A == 2:
                    continue
                if max(0, abs(Y - r + delta) - L) ** 2 > 8 * L:
                    continue
                if abs(abs(2 * r - delta) - root(eta * eta / 5)) > 2 * root(8 * iv) + 2 * L + 2 * iv + Q(1, 10 ** 10):
                    continue
                yield (q, b, t, e, A, Y, m)

def fresh(B=2000):
    for H, I, f in pairgen(B):
        if f == 6:
            continue
        for z in ff4(H, I, f, B):
            yield (H, I, f, *z)

def large(W, B=10 ** 6):
    opt = {}
    for H, I, f, *z in W:
        if (H, I, f) not in opt:
            opt[H, I, f] = set(ff4(H, I, f, B))
        if tuple(z) in opt[H, I, f]:
            yield (H, I, f, *z)

def smalltr(z):
    H, I, f, q, b, t, e, A, Y, m = z
    assert H == H3
    i, k = I
    if k % 9 == 0 or (k % 3 == 0 and i % 2):
        return False
    if f == 5:
        return False
    if f == 7:
        assert k % 7
        return False
    if f == 4 and A == 2:
        return True
    L = list(fl(fr(*z[:-1])))
    if not L:
        return False
    assert I == (3, 5) and f == 8
    return True

@cache
def gs(f, B):
    return sorted(set((g * h * h for g in range(1, 5 * f + 1) if sq(g * f) or sq(5 * g * f) for h in range(1, isqrt(B // g) + 1) if g * h * h >= f)))

@cache
def trial(n):
    C, coef = chars(n)
    return (C, tr(n))

def nset(h, i, f, g, l, tau=1, det=1):
    """l=1 for separate K-pairs, 2 for a relative quadratic extension."""
    H, I = (h, i)
    h, a = H
    i, b = I
    L = lcm(f, g, a, b)
    U = L - L // f - L // g - L // a * chars(h)[0] - L // b * chars(i)[0]
    if U <= 0 or U % 4 == 0:
        return
    cond = 5 ** ((1 + h + i) % 2) * f * g * abs(det)
    JJ = [j for j in (0, 1) if l > 1 or sq(5 ** j * cond)]
    E = (U * U * L ** 4 + 2 * L ** 2) ** 2 + 2
    z1 = L // a * chars(h)[0]
    z2 = L // b * chars(i)[0]
    for j in JJ:
        n = max(h, i) + 1
        n += (j - n) % 2
        while True:
            C, T = trial(n)
            if T > E:
                break
            if C % U == 0:
                k = L * (C // U)
                if k % 2 == 0 and (j or (k % 5 == 0 and (h % 2 == 0 or k // a % 5 == 0) and (i % 2 == 0 or k // b % 5 == 0))):
                    if not tau or not (U * (T - 2) + z1 * (tr(h) - 2) + z2 * (tr(i) - 2)) % L:
                        yield (n, k)
            n += 2

@cache
def static(f, g):
    if (f % 4 == 2) != (g % 4 == 2):
        return False
    for h in (f, g):
        for p in (3, 7):
            if h % p == 0 and h % (p * p) != 0 and (g + f) % (p * p):
                return False
    return True

def mid(W, B=999999):
    S = sorted(set(((H, I, f, m, A) for H, I, f, q, b, t, e, A, Y, m in W)))
    for H, I, f, m, A in S:
        for g in gs(f, B):
            if g < 2000 or not static(f, g):
                continue
            for n, k in nset(H, I, f, g, m):
                if f == 4 and A == 2 and n % 3:
                    continue
                if H == H3 and (n % 2 == 0 or k % 9 == 0):
                    continue
                yield (H, I, f, m, A, g, n, k)

def tlarge(B=10 ** 6):
    S = []
    for n in range(3, 421, 6):
        F, L = chars(n)
        assert n % 2 and tr(n) - 2 == L * L
        for t in range(354, B + 1):
            if L % t == 0 and F % (17 * t * t - 15) == 0:
                S.append((n, t))
    return S

def proximity(U):
    """Finite net for the unit ratios. Use an approximation only in the net."""
    u = Q(2618034, 10 ** 6)
    Z = [1] + [1 / (1 - (-u * u) ** (-h)) for h in range(1, 6)]
    V = [1] + [1 + e * u ** i for i in range(-9, 2, 2) for e in [-1, 1]]
    W = [1 - u * u] + [sum(((-u * u) ** (-h * x) for x in range(j + 1))) for h in range(1, 6) for j in range(1, 5 // h + 1)]
    R = set()
    for H, I, f, q, b, t, e, A, Y, m in U:
        if f != 4:
            continue
        assert H == H3 and A == 2
        r = Q(5, 12) - data(I)[0]
        assert Q(17, 300) <= r < Q(1, 3)
        for l in (1, 2):
            a = Q(4 - l, 4) / r - 1
            assert 0 < a < 13
            assert a.numerator // a.denominator + 1 - a > Q(1, 1000)
            for z in W + [s * t for s in Z for t in V]:
                assert min(abs(a - z), abs(a - (1 - z))) > Q(1, 500)
        R.add(I)
    return sorted(R)

def verify8():
    z = [(3, 1, 0, 1), (3, 0, 0, 1), (5, -1, 0, 3), (5, 1, 0, 5), (8, 1, 0, 2)]
    frames = list(fl(z))
    assert len(frames) == 2
    bad, = [D for D in frames if D[1][1]]
    good, = [D for D in frames if not D[1][1]]
    for r in good:
        assert not dot(r, (1, 0, 0, 1, 0, -4, 1, 1))
        assert not dot(r, (0, 1, -1, 1, 0, -2, 0, 1))
        assert not dot(r, (0, 0, 4, -5, -3, 6, -1, 0))
    p, q, r, s, t = bad
    for w in [(-1, 1, 6, -9, 0, 0, 1, 0), (2, -1, -6, 9, -3, 0, 0, 1), (0, 0, 0, 0, -1, 1, 0, 0)]:
        assert w[3] == -9 * w[1] and all((dot(W, w) == 0 for W in bad))
    assert tr(421) > ((17 * 10 ** 12) ** 2 * (120 * 10 ** 12) ** 4 + 2 * (120 * 10 ** 12) ** 2) ** 2 + 2
    assert not tlarge()

def run():
    X = list(cases())
    assert X == [((1, 3), 4, (Q(1, 3), Q(-1, 3), 2, Q(1, 2))), ((1, 4), 4, (Q(1, 2), Q(-1, 2), 2, Q(1, 2)))]
    print('Large static five, one large moving codegree', len(X))
    S = list(pairgen())
    W = list(fresh())
    V = list(large(W))
    print('  small pairs, triples, indicators, high range', len(smallset()), len(S), len(W), len(V))
    z = list(mid(W))
    assert [(H, I, f, m, A, g, n) for H, I, f, m, A, g, n, k in z] == [(H3, (3, 6), 8, 1, 4, 2888, n) for n in (27, 81)]
    assert all((not smalltr(x) for x in W if x[0:3] == (H3, (3, 6), 8)))
    print('  middle range, before the partner at three', len(z))
    assert len(V) == 83
    tail = Counter(((H, I, f, m) for H, I, f, q, b, t, e, A, Y, m in V if H != H3))
    assert tail == {((1, 4), (1, 4), 4, 1): 2, ((1, 4), (1, 4), 4, 2): 1, ((4, 20), (1, 4), 4, 1): 1, ((2, 10), (2, 10), 4, 2): 1, ((2, 10), (2, 10), 5, 2): 1}
    for H, I, f, q, b, t, e, A, Y, m in V:
        if H == H3:
            continue
        if f == 4:
            assert A == 2
        if H == (4, 20):
            assert t == Q(1, 2)
        if H == (2, 10):
            assert b == e == Q(-1, 2) and q == t == (Q(3, 10) if f == 4 else Q(1, 2))
    U = [z for z in V if z[0] == H3 and smalltr(z)]
    assert len(U) == 51
    assert [z[:-1] for z in U if z[2] != 4] == [(H3, (3, 5), 8, Q(1, 3), -Q(1, 3), Q(2, 5), -Q(4, 5), 2, Q(1, 60))]
    print('  short pair after local and frame tests', len(U))
    print('  four, possible pairs before unit test', proximity(U))
    verify8()
    print('  eight, two frames, no final parameter')
if __name__ == '__main__':
    run()
