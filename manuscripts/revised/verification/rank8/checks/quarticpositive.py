"""Simple commutative quartic case. Two full orbits, positive realization.

The first calculation uses bounded supplementary codegrees and the second
indicator when the global dimension exceeds 10^22. The second matches the
two primitive rays below this bound. Coordinates are in sixteenths.
"""
from fractions import Fraction as Q
from collections import Counter
from itertools import product
from math import lcm, prod, isqrt
from quartic_field import Field, ONE, Dimension, minus, plus, scale, divide, fourier_num, integral_basis, reduce_basis, sphere
from quarticdouble import M0, conductors, atmost, init, case, root, hs, square_root
eps = Q(1, 10 ** 7)


# Large dimension. Use the inequalities before choosing the indicator.
def candidates():
    for ds in conductors():
        M = M0(ds, 5)
        if not M or 5 * prod(ds) > 20 * M ** 3:
            continue
        assert case(ds)
        K = Field(ds)
        for f, n in init(K, 20 * M ** 3, M, M):
            adj = K.adjugate(f)
            t0 = Q(adj[0], 4 * n)
            for h in range(int(t0) + 1, int(5 * t0) + 1):
                V = scale(f, h)
                if not atmost(K, V, M):
                    break
                N = n * h ** 4
                if N < 5 * K.disc or N % K.disc:
                    continue
                t = t0 / h
                s = 1 - t
                if s < Q(1, 4):
                    continue
                y = 4 * s + 1 / s - 4
                d = Dimension(K, V, N)
                if any((b * g > 1 for b, g in zip(ds, d.squares))):
                    continue
                if s > sum((root(1 / Q(g) - b) for b, g in zip(d.squares, ds))) + eps:
                    continue
                if any((l * s + y > hs(ds, l) * Q(707107, 10 ** 6) + eps for l in (Q(2), Q(3), Q(4)))):
                    continue
                yield d


# The second indicator at the supplementary character.
def testz(d, b):
    K = d.K
    s = 1 - d.s
    Q0 = 1 - d.trace(b)
    if Q0 < max(4 * s + 1 / s - 4, 1 - 2 * s, 2 * s - 1, 3 * (s * s + d.s ** 2) - 1 - s):
        return 0
    if Q0 ** 2 / s + d.trace(K.mul(b, b)) > 8:
        return 0
    a, h, k = K.ds
    assert h != k or h % 2 == 0 or K.ds == (5, 15, 15)
    for l, m in [(4, 1), (3, 1), (2, 1), (2, -1), (1, 0), (0, 1), (1, 1), (5, 1), (1, -1)]:
        bs = fourier_num(K, K.mul(d.adj, plus(scale(ONE, l), scale(b, m))))
        sm = eps
        for i, (e, f) in enumerate(zip(K.ds, bs)):
            num = Q(max(l * l, 4 * m * m))
            if e % 2:
                if i and h == k:
                    num = Q(l * l + m * m)
                else:
                    y = m if e % 8 == 1 else -m
                    num = max((l + y) ** 2, (Q(l, 2) - y) ** 2, y * y)
            v = Q(num, e) - Q(f, 32 * d.n ** 2)
            if v < 0:
                return 0
            sm += root(v)
        if abs(l * s + m * Q0) > sm:
            return 0
    return 1


# Enumerate an ellipsoid one parity coset at a time.
def zs(d):
    K = d.K
    B = integral_basis(K.ds).copy()
    sol = []
    for e in product(range(2), repeat=4):
        w = tuple((sum((x * y for x, y in zip(e, r))) for r in zip(*B)))
        r = minus(K.mul(w, w), d.w)
        if any((x % 2 for x in r)) or not K.integral(divide(r, 2)):
            continue
        sol.append(e)
    if not sol:
        return
    R = reduce_basis(B, lambda v, w: d.trace(K.mul(v, w)) / 8)
    sol = []
    for e in product(range(2), repeat=4):
        w = tuple((sum((x * y for x, y in zip(e, r))) for r in zip(*B)))
        r = minus(K.mul(w, w), d.w)
        if any((x % 2 for x in r)) or not K.integral(divide(r, 2)):
            continue
        sol.append(e)
    for e in sol:
        z = [0] * 4
        T = [d.trace(w) for w in B]
        s = 1 - d.s
        high = min(1 - (4 * s + 1 / s - 4), 2 * s, 2 * d.s)
        low = max(0, 1 - min((hs(K.ds, Q(j)) * Q(707107, 10 ** 6) + eps - j * s for j in (2, 3, 4))))
        if low > high:
            continue

        def rec(i, cost, t):
            r = isqrt(int(cost / R[i][i])) + 1
            c = sum((z[j] * R[j][i] for j in range(i + 1, 4)))
            a = -c // 1
            for x in range(a - r + (a - r + e[i]) % 2, a + r + 1, 2):
                z[i] = x
                u = t + x * T[i]
                if not i and (not low <= u <= high):
                    continue
                l = cost - (x + c) ** 2 * R[i][i]
                if l < 0:
                    continue
                if i:
                    yield from rec(i - 1, l, u)
                else:
                    if (1 - u) ** 2 > 8 * s * l:
                        continue
                    b = tuple((sum((x * y for x, y in zip(z, r))) for r in zip(*B)))
                    if testz(d, b):
                        yield b
        yield from rec(3, Q(1), Q(0))


# Columns of the four conjugate rows, up to signs and permutations.
def frames(f):
    K = f.K
    L = [z for z in sphere(integral_basis(K.ds).copy(), lambda x, y: f.trace(K.mul(x, y)), True) if K.sign(z) > 0 and f.trace(K.mul(z, z)) < 1]
    C = len(L)
    if ONE not in L:
        return
    r = L.index(ONE)
    I = range(C)
    M = [[f.trace(K.mul(x, y)) for y in L] for x in L]
    W = [M[i][i] for i in I]
    U = lcm(*(u.denominator for x in M for u in x))
    G = [[int(t * U) for t in row] for row in M]
    Q = [U * G[i][i] for i in I]
    A = [[t * t for t in v] for v in G]

    def rec(Y, a, B):
        if not any(B):
            if sum((W[i] for i in Y)) != 4:
                return
            if any((sum((G[j][i] * G[k][i] for i in Y)) != U * G[j][k] for j in I for k in I)):
                return
            P = tuple((tuple((U * int(t == u) - G[i][j] for t, i in enumerate(Y))) for u, j in enumerate(Y)))
            yield (tuple((L[i] for i in Y)), P, U)
            return
        if len(Y) == 8:
            return
        for i in range(a, C):
            if any((k > h for k, h in zip(A[i], B))):
                continue
            yield from rec(Y + [i], i, [h - k for k, h in zip(A[i], B)])
    yield from rec([r], 0, [h - k for k, h in zip(A[r], Q)])


# Bounded dimension. First impose the mass and scale conditions.
def flist(M, K):
    for f, n in init(K, M ** 4, M, M):
        a = K.adjugate(f)
        T = Q(a[0], 4 * n)
        mi = 4 * T / 3
        sq = fourier_num(K, a)
        for k in range(-(-mi // 1), int(32 * T) + 1):
            if not atmost(K, scale(f, k), M):
                break
            N = k ** 4 * n
            if N < 5 * K.disc or N % K.disc:
                continue
            if any((m * c > 32 * n * n * k * k for m, c in zip(sq, K.ds))):
                continue
            s = 1 - T / k
            m = Q(k * f[0], 16)
            if any((l * s + 4 * s + 1 / s - 4 > hs(K.ds, l) * Q(707107, 10 ** 6) + 4 * l / m + 4 * root(8 / m) for l in (Q(2), Q(3), Q(4)))):
                continue
            yield (k, s, scale(f, k), N, sq, n)


# The content of F divides the content of D.
def dlo(K, M, B):
    F = list(flist(M, K))
    if not F:
        return
    L = []
    for k, s, v, N, sq, n in F:
        x, y = (s.numerator, s.denominator)
        step = x * k
        L.append((step, y, k, v, N, sq, n))
    for w, n in init(K, B * 4000 ** 3, B, 4000):
        if any((K.sign(minus(w, v)) <= 0 for v in K.orbit(w)[1:])):
            continue
        adj = K.adjugate(w)
        A = Q(adj[0], 4 * n)
        r, t = (A.numerator, A.denominator)
        for step, y, k, v, N, sq, nn in L:
            if r * y % (t * step):
                continue
            h = k * r * y // (t * step)
            J = h ** 4 * n
            if J % 2 or J % K.disc or J % N or (not square_root(J // N)):
                continue
            d = scale(w, h)
            if not atmost(K, d, B):
                continue
            if K.sign(minus(d, v)) <= 0:
                continue
            f = Dimension(K, v, N)
            alpha = K.mul(d, f.adj)
            if any((i % N for i in alpha)) or not K.integral(divide(alpha, N)):
                continue
            D = Dimension(K, d, J)
            if any((z * (i + j) > 1 for z, i, j in zip(K.ds, D.squares, f.squares))):
                continue
            if any((K.sign(minus(D.units[i], g)) <= 0 for i in range(1, 4) for g in K.orbit(D.units[i])[1:] + K.orbit(f.units[i]) + (scale(ONE, 2),))):
                continue
            yield (D, f)


# Unit coefficients for products of distinct translates.
def pjoint(d, f):
    K = d.K
    A = [(ONE, ONE)]
    for u, v in zip(d.units[1:], f.units[1:]):
        L = [(K.mul(u, w), K.mul(v, h)) for w, h in A]
        if any(((d.trace(w) + f.trace(h)).denominator != 1 for w, h in L)):
            return False
        A += L
    return True


# Complete the supplementary rows using the other trace form.
def Drows(d, f, L, P, U):
    K = d.K
    M = list(sphere(integral_basis(K.ds).copy(), lambda x, y: d.trace(K.mul(x, y)), True))
    ell = [[x for x in M if U * d.trace(K.mul(x, x)) == P[i][i] and U * d.trace(x) == P[0][i]] for i, z in enumerate(L)]

    def rec(A):
        if len(A) == len(L):
            yield A
            return
        i = len(A)
        for x in ell[i]:
            if all((U * d.trace(K.mul(x, y)) == P[i][j] for j, y in enumerate(A))):
                yield from rec(A + [x])
    yield from rec([ONE])


# Recover the signs from the positive row and use character inversion.
def checkL(d, f, L, A):
    K = d.K
    X = [(scale(x, K.sign(x)), scale(y, K.sign(x))) for x, y in zip(A, L)]
    for x, y in X[1:]:
        if K.sign(minus(x, ONE)) <= 0:
            return 1

    def c(i, j, k):
        a, b = X[i]
        u, v = X[j]
        r, s = X[k]
        return d.trace(K.mul(K.mul(a, u), r)) + f.trace(K.mul(K.mul(b, v), s))
    I = range(8)
    T = [[[c(i, j, k) for k in I] for j in I] for i in I]
    if any((x.denominator != 1 for a in T for b in a for x in b)):
        return 2
    if any((x < 0 for a in T for b in a for x in b)):
        return 3
    for i in range(1, 8):
        S = {0, i}
        for _ in I:
            S.update({k for j in list(S) for k in I if T[i][j][k]})
        if len(S) < 8:
            return 4
    return 5

def high():
    C = Counter()
    R = []
    for f in candidates():
        K = f.K
        C[K.ds] += 1
        for b in zs(f):
            if K.ds == (5, 15, 15) and f.w == (360, 120, 0, 0):
                assert b == (56, 24, 0, 0) and f.trace(b) == Q(2, 5)
                R.append((K.ds, f.w, b, 'mode five'))
                continue
            a = r = 0
            for L, P, U in frames(f):
                a += 1
                if any((P[0][0] * P[i][i] == P[i][0] ** 2 and abs(P[i][0]) <= P[0][0] for i in range(1, len(P)))):
                    continue
                r += 1
                for v in product((1, -1), repeat=len(L) - 1):
                    w = (1,) + v
                    z = tuple((sum((x * y for x, y in zip(row, w))) for row in zip(*L)))
                    assert z != b
            R.append((K.ds, f.w, b, (a, r)))
    print('Two quartic orbits above the bound', sorted(C.items()), sum(C.values()))
    print('  second indicators, then frames', R)
    assert sum(C.values()) == 218 and len(R) == 7

def low():
    counts = Counter()
    R = []
    for ds in conductors():
        m = M0(ds, 5)
        if not m:
            continue
        assert case(ds)
        K = Field(ds)
        assert hs(ds, Q(4)) * Q(707107, 10 ** 6) < Q(3471, 1000)
        for d, f in dlo(K, m, 10 ** 22):
            counts[ds] += 1
            if not pjoint(d, f):
                continue
            A = list(frames(f))
            Z = Counter()
            for L, P, U in A:
                assert len(L) == 8
                for X in Drows(d, f, L, P, U):
                    Z[checkL(d, f, L, X)] += 1
            assert not Z[5]
            R.append((ds, d.w, f.w, len(A), sorted(Z.items())))
    print('Two quartic orbits through the bound', sorted(counts.items()), sum(counts.values()))
    print('  after translating the vacuum', R)
    assert len(R) == 2 and sum(counts.values()) == 26

def run():
    high()
    low()
if __name__ == '__main__':
    run()
