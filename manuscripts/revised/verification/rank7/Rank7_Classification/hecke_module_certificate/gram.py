"""Recover the two Hecke duals by integral Morita Gram matrices.

No modular data, categorification list, or numerical eigenvalues enter
the reconstruction. Compare the tensors with the catalogue at the end.
"""
from collections import defaultdict
from fractions import Fraction
from itertools import product
from pathlib import Path
import json

from verify import G

if not __debug__:
    raise SystemExit("Run with assertions enabled (no -O).")

def eye(n):
    return tuple(tuple(int(i == j) for i in range(n)) for j in range(n))


def tr(A):
    return tuple(zip(*A))


def dot(x, y):
    return sum(i*j for i, j in zip(x, y))


def mul(A, B):
    cols = tr(B)
    return tuple(tuple(dot(x, y) for y in cols) for x in A)


def lin(coeffs, mats):
    return tuple(tuple(dot(coeffs, z) for z in zip(*rows)) for rows in zip(*mats))


def exact(A):
    assert all(int(x) == x for row in A for x in row)
    return tuple(tuple(map(int, row)) for row in A)


def inverse(A, det):
    n = len(A)
    M = [list(map(Fraction, x+y)) for x, y in zip(A, eye(n))]
    d = 1
    for i in range(n):
        k = next(k for k in range(i, n) if M[k][i])
        if i != k:
            M[i], M[k] = M[k], M[i]
            d *= -1
        t = M[i][i]
        d *= t
        M[i] = [x/t for x in M[i]]
        for j in range(n):
            if j != i:
                M[j] = [a-M[j][i]*b for a, b in zip(M[j], M[i])]
    assert abs(d) == det
    return tuple(tuple(row[n:]) for row in M)


def powers(A):
    L = [eye(len(A))]
    for _ in range(6):
        L.append(mul(L[-1], A))
    return L


def graph(letter):
    return tuple(tuple(int(j in row) for j in range(10)) for row in G[letter])


def hecke_words():
    W = {(0, 1, 2, 3): ('', eye(10))}
    for _ in range(6):
        for pi, (word, A) in list(W.items()):
            for i, s in enumerate('abc'):
                if pi[i] < pi[i+1]:
                    q = list(pi)
                    q[i], q[i+1] = q[i+1], q[i]
                    B = mul(A, graph(s))
                    assert W.setdefault(tuple(q), (word+s, B))[1] == B
    assert len(W) == 24
    return [(w, A) for w, A in W.values() if A[0][0]]


def partitions(R, target):
    """All nonnegative decompositions of target in the nonzero rows of R."""
    def rec(i, rest):
        if i == len(R):
            if not any(rest):
                yield ()
            return
        m = 0
        while min(rest) >= 0:
            for z in rec(i+1, rest):
                yield (m,)+z
            rest = tuple(a-b for a, b in zip(rest, R[i]))
            m += 1
    return rec(0, target)


def ten():
    short = hecke_words()
    assert [(w, A[0][0]) for w, A in short] == [('', 1), ('bacb', 1), ('abcba', 1)]
    I = eye(10)
    gram = lin((1, 1, 1, -1), [A for _, A in short] + [(I[0],)+((0,)*10,)*9])
    supports = {0: '25', 2: '56', 3: '136', 1: '124', 9: '126'}
    v = {i: tuple(int(str(j) in s) for j in range(1, 7)) for i, s in supports.items()}
    v[4] = v[7] = v[3]
    v[6] = v[2]
    v[5] = tuple(a+b for a, b in zip(v[2], v[9]))
    v[8] = tuple(a+b-c for a, b, c in zip(v[3], v[1], v[9]))
    P = tuple(v[i] for i in range(10))
    assert mul(P, tr(P)) == gram
    S = list(map(graph, 'abc'))
    B = [I]
    for row in tr(P):
        rows = {0: row}
        for _ in range(9):
            for i, u in list(rows.items()):
                for T in S:
                    j, = [j for j in range(10) if i != j and T[i][j]]
                    nxt = tuple(b-T[i][i]*a for a, b in zip(u, mul((u,), T)[0]))
                    assert rows.setdefault(j, nxt) == nxt
        A = tuple(rows[j] for j in range(10))
        assert A == tr(A) and min(map(min, A)) >= 0
        assert all(mul(A, T) == mul(T, A) for T in S)
        B.append(A)
    assert B[4] == graph('x')
    Y = tr(tuple(v[i] for i in supports))
    Z = []
    for j in range(7):
        H = mul(B[4], B[j])
        unit = int(j == 4)
        tail, = partitions(Y, tuple(H[0][i]-unit*I[0][i] for i in supports))
        Z.append((unit,)+tail)
        assert lin(Z[-1], B) == H
    lists = ('4', '1256', '124', '56', '02', '13', '1366')
    assert Z == [tuple(s.count(str(i)) for i in range(7)) for s in lists]
    Z = tuple(Z)
    F = powers(Z)
    L = inverse(tuple(A[0] for A in F), 4)
    N = tuple(exact(lin(c, F)) for c in L)
    assert all(mul(B[i], B[j]) == lin(N[i][j], B) for i, j in product(range(7), repeat=2))
    assert annihilated(Z)
    print("Rank-ten module. All seven matrices recovered, determinant of absolute value four.")
    return N, L


def lists(a=6, b=8, c=14, last=(0, 1)):
    if a < 0 or b < 0 or c < 0 or a*c < b*b:
        return
    if a+c == 0:
        yield ()
        return
    for x, y in product(range(3), range(4)):
        if (x, y) >= last:
            for q in lists(a-x*x, b-x*y, c-y*y, (x, y)):
                yield ((x, y),)+q


def symmetric(R):
    options = []
    for i, (a, b) in enumerate(R):
        D = defaultdict(list)
        for row in partitions(R, (2*b, 2*a+2*b)):
            D[row[:i]].append(row)
        options.append(D)
    def rec(A=()):
        i = len(A)
        if i == len(R):
            yield A
            return
        for row in options[i].get(tuple(v[i] for v in A), ()):
            yield from rec(A+(row,))
    yield from rec()


def annihilated(A):
    # Multiply the factors of x(x-1)(x-2)(x^2-2x-4)(x^2+x-1).
    I = eye(len(A))
    B = mul(A, A)
    Y = mul(lin((1, -2, -4), (B, A, I)), lin((1, 1, -1), (B, A, I)))
    H = mul(A, lin((1, -3, 2), (B, A, I)))
    return all(not dot(x, y) for x in Y for y in H)  # H is symmetric


def connected(A):
    s = {0}
    for _ in range(len(A)-1):
        s |= {j for i in s for j, v in enumerate(A[i]) if v}
    return len(s) == len(A)


def mixed():
    counts = []
    good = {}
    for R in lists():
        a = b = c = 0
        for A in symmetric(R):
            a += 1
            if annihilated(A):
                b += 1
                if connected(A):
                    c += 1
                    if all((x+y) % 2 == 0 for x, y in R):
                        assert any(x % 2 for x, y in R)
                        continue
                    good.setdefault(R, []).append(A)
        counts.append((a, b, c))
    assert counts == [(0, 0, 0), (4446, 156, 0), (3, 2, 2), (1, 1, 0),
                      (0, 0, 0), (26, 1, 1), (1, 1, 1)]
    R, = good
    assert R == ((0, 1), (0, 1), (1, 2), (1, 2), (2, 2))
    assert len(good[R]) == 2 and {A[2][2] for A in good[R]} == {1, 2}
    targets = tuple((a+b, a+2*b) for a, b in R)
    pairs = []
    n = 0
    for C in product(*(list(partitions(R, t)) for t in targets)):
        if mul(tr(C), R) == targets:
            n += 1
            for X, Y in product(good[R], repeat=2):
                if mul(X, C) == mul(C, Y):
                    pairs.append((X[2][2], Y[2][2]))
    assert n == 8 and pairs == [(1, 1)]*8
    print("Mixed modules.", counts, "Eight bridge matrices.")
    return next(A for A in good[R] if A[2][2] == 1)


def two(L):
    W = mixed()
    U = tuple(exact(lin(c, powers(W))) for c in L)
    assert U[0] == eye(5) and U[4] == W
    idx = list(product(range(5), repeat=2))
    G0 = tuple(tuple(sum(A[i][k]*A[j][l] for A in U) - (i == j and k == l)
                     for k, l in idx) for i, j in idx)
    piv = (0, 1, 2, 3, 10, 4)
    M = ((1, 1, 0, 0, 0, 0), (1, 0, 1, 1, 0, 0), (3, 1, 1, 0, 1, 0),
         (3, 1, 0, 1, 0, 1), (3, 1, 0, 1, 1, 0), (3, 2, 1, 1, 1, 1))
    assert mul(M, tr(M)) == tuple(tuple(G0[i][j] for j in piv) for i in piv)
    B = exact(mul(tr(tuple(G0[i] for i in piv)), inverse(tr(M), 6)))
    assert mul(B, tr(B)) == G0
    assert min(map(min, B)) >= 0
    assert tuple(3*v for v in B[13]) == tuple(6*p+3*q+x+y+2*w for p, q, x, y, z, w in tr(M))
    A = [eye(5)] + [tuple(v[i:i+5] for i in range(0, 25, 5)) for v in tr(B)]
    assert [A.index(tr(x)) for x in A] == [0, 1, 2, 4, 3, 5, 6]
    A = [A[i] for i in (0, 1, 5, 6, 2, 4, 3)]
    def positions(Y):
        return tuple(Y[i][j] for i, j in (idx[k] for k in (0, 1, 2, 3, 4, 10, 12)))
    P = inverse(tuple(map(positions, A)), 12)
    H = tuple(exact(mul(tuple(positions(mul(Y, Z)) for Z in A), P)) for Y in A)
    assert all(mul(A[i], A[j]) == lin(H[i][j], A) for i, j in product(range(7), repeat=2))
    print("Rank-two module. Gram minor 36, action minor of absolute value twelve.")
    return H


if __name__ == '__main__':
    N, L = ten()
    H = two(L)
    rings = json.loads((Path(__file__).resolve().parents[1]/'realized_rings.json').read_text())['rings']
    for name, cube, mu in [('HeckeDual', N, 10), ('Exceptional', H, 19)]:
        r, = [u for u in rings if u['id'] == name]
        assert json.loads(json.dumps(cube)) == r['N']
        assert max(max(map(max, A)) for A in cube) == mu
        print(name, "agrees at all 343 entries. Maximum", mu)

