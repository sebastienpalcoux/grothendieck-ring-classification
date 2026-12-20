'One genuine quadratic pair, two rational codegrees. Exact interval tests.'
from fractions import Fraction as F
from collections import Counter
from functools import cache
from itertools import product
from math import prod
from quarticfour import high, ds, cyclic, factors, oddpart, ordp, H2, windows, root, indicators, TWO
from quarticlarger import indices, parts, ab
from quartictwopairs import quadratic_rows, averages, square
from quartictwogenuine import short as pairs
from quarticbigpole import iw, pre
from quarticrat import upper
LIMIT = 2000
EPS = F(1, 10 ** 7)

# The short quadratic rays used for the test with one or two large rational lengths.
def elements():
    for d in sorted({ph[i][0] for ph in high() for i in indices(ph)}):
        for v, X, Y, m in pairs(d):
            yield (d, v, X, Y, m)

def evsmall():
    for M in elements():
        d, v, X, Y, m = M
        z = F(X, m * v)
        for a, j, b, c, E in iw(*M):
            if E > 8:
                continue
            if all((2 * d * (l * F(Y, m * v) + n * c) ** 2 <= H2(pre(d)[0][0][pre(d)[0][1]], l, n) for l, n in [(2, 1), (2, -1), (4, 1), (1, 1)])):
                yield (M, a, j, z, b, c, E)

@cache
def R1(g):
    return tuple((c for c in indicators(g, 1) if c * c <= 8 * g))

@cache
def R2(g):
    return tuple((c for c in indicators(g, 2) if c * c <= 16 * g))

def elig(g):
    return [d for d in quadratic_rows(g) if d > 0 or square(g // -d)]

# At a quadratic length at least 2000, first bound each rational length by 160.
def rationals():
    for g in range(8, 161):
        for h in range(g, 161):
            if (g % 4 == 2) != (h % 4 == 2):
                continue
            if F(4 + max(R1(g)), g) + F(4 + max(R1(h)), h) > F(109, 100):
                for t, u in product(R1(g), R1(h)):
                    if h == g and t > u:
                        continue
                    if g % 4 == 2 and h * (t - 1) + g * (u - 1):
                        continue
                    yield (g, t, h, u, 0)
        if F(8 + max(R2(g)), g) > F(109, 100):
            for delta in elig(g):
                for a in averages(g, delta):
                    yield (g, F(a, 2), g, F(a, 2), delta)

# Reciprocal mass, second indicator mass and the Parseval cost.
def rsq(g, t, h, u, delta):
    return (F(1, g) + F(1, h), F(t, g) + F(u, h), F(t * t, g) + F(u * u, h))

def smallrs():
    for r in rationals():
        g, t, h, u, delta = r
        x, y, E = rsq(*r)
        if 4 * x + y <= F(109, 100) or 2 * x + y <= F(3, 5) or E > 8 - 2 * (delta < 0) or (4 * (F(t, g) ** 2 + F(u, h) ** 2) > 1):
            continue
        yield r

# Weighted Fourier cost with the contribution of the reciprocal of the large length.
@cache
def price(ph, i, l, n):
    return sum((root((F(3, 2) if i == j else 1) * H2(q, l, n)) for j, q in enumerate(ph))) + EPS + F(2 * l, LIMIT)

# Permitted primitive norms from the determinant and local quadratic norm.
@cache
def valid(ph, i, g, h, delta):
    d = ph[i][0]
    a = abs(delta) if delta else g * h
    return tuple((v for v in parts(d) if cyclic(ph) % oddpart(a * d * v) == 0 and (not ordp(a * d * v * prod(ds(ph))) % 2 or all((t % 2 == 0 for t in ds(ph))))))

def coarse():
    P = [(p, i) for p in high() for i in indices(p)]
    assert max((price(p, i, 4, 1) - F(8, LIMIT) for p, i in P)) < F(3773, 1000)
    assert max((price(p, i, 2, 1) - F(4, LIMIT) for p, i in P)) < F(2251, 1000)
    for r in smallrs():
        g, t, h, u, delta = r
        x, y, E = rsq(*r)
        c = 2 * root((8 - 2 * (delta < 0) - E) / LIMIT)
        for p, i in P:
            if 2 * (1 - x) + 1 - y > price(p, i, 2, 1) + c:
                continue
            v = valid(p, i, g, h, delta)
            if not v:
                continue
            if all((l * (1 - x) + n * (1 - y) <= price(p, i, l, n) + abs(n) * c for l, n in TWO)):
                yield (p, i, r, v)

@cache
def prices2(p, i, delta, t):
    d = p[i][0]
    V = []
    for l, n in tuple(TWO) + ((2, -1),):
        C, h, _ = ab(p, i, l, n)
        r = h - 2 * d * (l * delta + n * t) ** 2
        if r < 0:
            return None
        V.append((l, n, C + root(r)))
    return V

# Upper bound on 4W from short relations. Zero marks an impossible row.
@cache
def gain(M):
    d, v, X, Y, m = M
    T, U = (m * X, m * Y)
    J = T // d
    G = (T - d % 2 * (2 * U - J)) // 4
    L = (U - d % 2 * J) // 2
    if any((G + k * (2 * L + k * J) == 2 for k in range(-8, 9))):
        return F(0)
    if J == 3 or any((G + k * (2 * L + k * J) == 4 for k in range(-8, 9))):
        return F(2, 5)
    if J == 5 or any((G + k * (2 * L + k * J) == 6 for k in range(-8, 9))):
        return F(1, 2)
    return F(4, 7)

# With g=0 omit both rational lengths. Otherwise omit just the larger one.
def test(D, p, i, g=0, a=0, h=10 ** 4):
    M, aa, j, z, b, q, E = D
    dd, v, X, Y, m = M
    high = 1 - z - (F(1, g) if g else 0)
    low = high - F(1 if g else 2, h)
    cap = min(gain(M), F(16, 33) if g == 8 else F(4, 7))
    if cap == 0 or low > upper(p, cap):
        return
    pw = prices2(p, i, F(Y, m * v), q)
    if not pw:
        return
    E0 = E + (F(a * a, g) if g else 0)
    if E0 > 8:
        return
    L0 = low * low + 2 * z * z + (F(4, g * g) if g else 0)
    V0 = 1 - 2 * b * b - (4 * F(a, g) ** 2 if g else 0)
    if L0 >= 1 or 2 * L0 > 1 + high or V0 < 0:
        return
    q0 = 1 - b - (F(a, g) if g else 0)
    err = root((8 - E0) * (1 if g else 2) / h)
    ql = max(q0 - err, 2 * low - 1, 1 - 2 * high, 3 * L0 - 1 - high, 4 * low - 3 + 2 * (1 - high) ** 2 / (1 - L0))
    qh = min(q0 + err, root(V0), root((8 - E0) * high))
    if ql > qh:
        return
    if not all((l * low + min(n * ql, n * qh) <= cost for l, n, cost in pw)):
        return
    r0 = max(low + (ql - 1) / 2, 5 * low - 2 * qh - 2, 4 * L0 - high - qh - 1, 12 * L0 - 5 * high - 3 * qh - 3)
    for l, n, cost in windows(p)[1]:
        if l * low + n * ql + r0 > cost + cap:
            return
    return True

def cands(A, H=10000):
    for D in A:
        M, a, j, z, b, q, E = D
        if not gain(M) or z + F(1, 8) + F(1, H) <= F(30025, 10 ** 5):
            continue
        for p, i in pre(M[0]):
            rate = upper(p, gain(M))
            if z + F(1, 8) + F(1, H) < 1 - rate:
                continue
            r = 1 - z - F(1, H)
            for g in range(8, 500):
                if r - F(1, g) > rate:
                    break
                for a0 in R1(g):
                    if test(D, p, i, g, a0, h=H):
                        yield (D, p, i, g, a0)

# Return the first exclusion, with 4 denoting the final two cases.
def test3(row, H=10000):
    D, p, i, g, c = row
    M, a, j, z, b, q, E = D
    d, v, X, Y, m = M
    assert M in ((5, 5, 5, 1, 3), (5, 5, 5, 1, 4), (5, 5, 10, 4, 7), (5, 5, 10, 4, 9))
    if any(((e - (prod(ds(p)) % l == 0)) % 2 for l, e in factors(m).items() if l > 2 and d * X * Y % l)):
        return 1
    assert m in (3, 4)
    if m == 4 or g % 4 == 2:
        if F(abs(c - 1), g) > root(F(8, H)) + F(1, H):
            return 2
    s0 = 1 - z - F(1, g) - F(1, H)
    Q0 = 1 - b - F(c, g)
    low = max(Q0 - root((8 - E - F(c * c, g)) / H), 2 * s0 - 1)
    top = Q0 + root((8 - E - F(c * c, g)) / H)
    gain3 = F(1, 2) if m == 3 else F(1, 6)
    R = max(s0 + (low - 1) / 2 + gain3, 5 * s0 - 2 * top - 2)
    if R > 1 or any((l * s0 + n * low + R > price + min(F(16, 33) if g == 8 else F(4, 7), gain(M)) for l, n, price in windows(p)[1])):
        return 3
    return 4

def run():
    A = list(coarse())
    print('Large quadratic length, two rational lengths', len(A))
    print('  conductors and pair discriminant', sorted(Counter(((ds(p), p[i][0]) for p, i, r, v in A)).items()))
    assert len(A) == 35 and max((r[2] for p, i, r, v in A)) == 40
    short = [D for D in evsmall() if D[3] + F(1, 8) + F(1, 10000) > F(30025, 100000)]
    assert not any((test(D, p, i, h=500) for D in short if D[3] + F(2, 500) > F(30025, 100000) for p, i in pre(D[0][0])))
    rows = list(cands(short))
    print('Large rational length, smaller one below 500', len(short), len(rows))
    print('  pairs', sorted(Counter((D[0] for D, p, i, g, c in rows)).items()))
    trials = Counter(map(test3, rows))
    print('  arithmetic and third rotation tests', sorted(trials.items()))
    last = [(ds(p), M, g, c, a, j) for D, p, i, g, c in rows for M, a, j in [D[:3]] if test3((D, p, i, g, c)) == 4]
    print('  last two possibilities', last)
    assert last == [((5, 15, 15), (5, 5, 5, 1, 4), 9, 1, a, j) for a, j in [(4, 0), (6, 2)]]
if __name__ == '__main__':
    run()
