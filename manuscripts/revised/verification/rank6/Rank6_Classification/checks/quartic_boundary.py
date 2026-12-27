"""Finite arithmetic for the independent consequences of the quartic center.

Run python3 -B quartic_boundary.py. Uses only the standard library and
the companion quartic modules and local numerical data.
"""

from collections import Counter
from itertools import product
from math import gcd, isqrt

from quartic_modular import (
    BRANCH,
    D,
    E,
    O,
    Poly,
    T,
    U,
    add,
    dot,
    eye,
    fusion,
    h,
    lin,
    r,
    rank_p,
    root,
    sub,
    transpose,
    units,
    verify,
    x,
    y,
)

if not __debug__:
    raise RuntimeError("Run without -O. The checks use assertions.")


N, dual = verify()
d = tuple((D * a).divide(48) for a in E[0])
even = tuple(j for j in range(40) if E[6][j] == E[0][j])
odd = tuple(j for j in range(40) if j not in even)
f = tuple(row.index(1) for row in N[6])
fixed = tuple(i for i in range(40) if f[i] == i)
assert even == tuple(range(12)) + tuple(range(30, 40))
assert fixed == (20, 21, 28, 29)
assert [i for i, a in enumerate(d) if a == U] == [0, 6]
assert 2 * U not in d and f[16] == 17


def galois():
    assert [k for k in units if D.sigma(k) == D] == [1, 23, 25, 47]
    assert T.count(8) == 2 and T.count(40) == 0
    perm = list(range(40))
    for i, j in (
        (4, 10),
        (5, 11),
        (12, 14),
        (13, 15),
        (22, 25),
        (23, 24),
        (36, 38),
        (37, 39),
    ):
        perm[i], perm[j] = j, i
    for i, j in enumerate(perm):
        assert 25 * T[i] % 48 == T[j]
        assert tuple(E[j][k] for k in perm) == tuple(e.sigma(25) for e in E[i])


def indicators(B, n):
    t = tuple(q * root[(n * e) % 48] for q, e in zip(E[0], T))
    return tuple(Poly(lin(v, t)).divide(48) for v in transpose(B))


def boundary_indicators():
    for half, B in enumerate(BRANCH):
        assert sum(indicators(B, 4)) == 12 * U - 6 * root[12]
        assert indicators(B, 2) == (U, U, U if half else -U, U, U, U)
        a = root[8] if half else O
        assert indicators(B, 3) == (
            U,
            O,
            a,
            U + root[8] - a,
            U + root[8] - a,
            2 * U + a,
        )


def cubic(b):
    def trace(order, k):
        left = tuple(q * root[order * e % 48] for q, e in zip(E[k], T))
        right = tuple(q * root[-order * e % 48] for q, e in zip(E[0], T))
        return sum(
            N[i][j][b] * (a * z)
            for i, a in enumerate(left)
            for j, z in enumerate(right)
        ).divide(48**2)

    return N[b][b][b], trace(2, b), trace(3, 0)


def semidefinite(M, v, k):
    """Test M >= k vv^t by successive integral Schur complements."""
    A = [[a - k * x * y for a, y in zip(row, v)] for row, x in zip(M, v)]
    while A:
        c = A[0][0]
        if c < 0 or (c == 0 and any(A[0])):
            return False
        if not c:
            A = [row[1:] for row in A[1:]]
            continue
        A = [[c * a - row[0] * b for a, b in zip(row[1:], A[0][1:])] for row in A[1:]]
        g = gcd(*(a for row in A for a in row))
        if g > 1:
            A = [[a // g for a in row] for row in A]
    return True


def local(b, wanted):
    M = [[(i == j) + N[b][i][j] for j in even] for i in even]
    accepted = set()
    for e in set(T[i] for i in even):
        ranges = [
            range(isqrt(M[i][i]) + 1 if T[j] == e else 1) for i, j in enumerate(even)
        ]
        for v in product(*ranges):
            if any(v) and semidefinite(M, v, 1):
                assert not semidefinite(M, v, 2)
                key = tuple(i for i, n in zip(even, v) for _ in range(n))
                assert sum(d[i] for i in key) == wanted[key] * (U + d[b])
                accepted.add(key)
    assert accepted == set(wanted)
    assert 2 * (U + d[b]) * (U + d[b]) * sum(a * a for a in wanted.values()) == D * D


def algebras():
    # Every noninvertible generates the even part together with the fermion.
    assert f[7] == 1
    assert all(N[i][dual[i]][7] and N[1][1][i] for i in even if i not in (0, 6))
    assert [i for i in even if T[i] == 0] == [0, 1, 8, 9]
    assert [i for i in odd if T[i] == 0] == [16, 17]
    assert d[1] == U + (6 * U + 4 * r) * x
    assert d[8] == U + (2 * U + 2 * r) * x
    assert d[9] == U + (4 * U + 2 * r) * x
    assert 4 * (U + d[1]) == D == (6 * U + 2 * h) * (U + d[8]) == 4 * d[16] == 4 * d[17]
    assert 2 * (U + d[1] + d[8] + d[9]) == D

    def norm(a):
        return a * a.sigma(13) * a.sigma(17) * a.sigma(13 * 17)

    assert norm(D) == 16 * 9216 * U
    hit = []
    for i, j, k in product(range(3), range(5), range(4)):
        a = norm(U + i * d[1] + j * d[8] + k * d[9])
        assert a == a[0] * U
        if 9216 % a[0] == 0:
            hit.append((i, j, k))
    assert hit == [(0, 0, 0), (0, 1, 0), (1, 0, 0), (1, 1, 1)]
    for b in (1, 8):
        L = [1, 8, 9, 16, 17]
        assert [
            v
            for v in product(range(2), repeat=5)
            if sum(a * d[i] for a, i in zip(v, L)) == d[b]
        ] == [tuple(int(i == b) for i in L)]
    assert cubic(1) == (17, 3 * U, 5 * U)
    assert cubic(8) == (2, 2 * U, 2 * U)
    local(1, {(0, 1): U, (6, 7): U, (8, 9): U, (2, 3): U, (4, 5): r, (10, 11): r})
    local(
        8,
        {
            (0, 8): U,
            (2, 6): U,
            (30, 32): U + h,
            (31, 33): U + h,
            (1, 9): 2 * U + h,
            (3, 7): 2 * U + h,
        },
    )


def gram(algebra):
    return tuple(
        tuple(sum(N[j][b][i] for b in algebra) for i in range(40)) for j in range(40)
    )


def lattices():
    A = (0, 1, 8, 9)
    # Over the even category, and for both possible rank-six boundaries.
    M = gram(A)
    for B in BRANCH:
        for i, j in product(even, repeat=2):
            assert dot(B[i], B[j]) == M[i][j]
    F = BRANCH[0]
    a, b = F[0], F[6]
    u = F[30]
    v = sub(sub(F[4], u), F[34])
    w = sub(add(u, v), F[34])
    assert (a, b, u, v, w) == (
        eye(6)[0],
        eye(6)[1],
        (0, 0, 0, 1, 1, 0),
        (0, 0, 1, 0, 0, 1),
        (0, 0, 1, 0, 0, -1),
    )
    assert all(F[i][3] == F[i][4] and (F[i][2] - F[i][5]) % 2 == 0 for i in even)
    for L in (A + (16, 17), A + (16, 16), A + (17, 17)):
        assert all(
            sum(row[i] for i in L) == L.count(j) * 48 * U for j, row in enumerate(E)
        )
    assert (
        rank_p(
            [[E[i][j].at() - 48 * (i == j) for j in (*A, 16, 17)] for i in range(40)]
        )
        == 4
    )

    # Indicators of the three free pairs of a possible rank-eight dual.
    for z in (16, 17):
        M = gram(A + (z, z))
        a = M[30]
        b = sub(sub(M[4], M[18]), M[30])
        c = sub(add(M[18], M[18]), M[4])
        g = (M[0], M[6], a, b, c)
        assert all(i >= 0 for row in g for i in row)
        for i, j in product(range(40), repeat=2):
            assert (
                sum((2 if k < 2 else 1) * row[i] * row[j] for k, row in enumerate(g))
                == 2 * M[i][j]
            )
        assert all(row[0] == row[6] == 0 for row in (a, b, c))
        assert indicators(transpose(g), 2) == (U, U, 2 * U, O, 2 * U)
        assert (d[30], d[4] - d[18] - d[30], 2 * d[18] - d[4]) == (
            2 * x,
            (U + h) * (y - U),
            2 * y,
        )


def defects():
    # Twice the dimension associated to a split or free lift in the
    # equivariantization of the crossed center.
    for k in range(0, 10, 2):
        hits = []
        for j in range(40):
            for m in (1, 2):
                u = m * (1 if f[j] == j else 2) * r * d[j]
                if 16 * D * D + (64 + 8 * k * k) * u * (u - D) == O:
                    hits.append((j, m))
        assert hits == ([] if k else [(j, 1) for j in (4, 5, 10, 11, 12, 13, 14, 15)])
    assert tuple(f[j] for j in (4, 5, 12, 14)) == (11, 10, 13, 15)
    assert tuple(dual[j] for j in (4, 5, 12, 14)) == (5, 4, 13, 15)


def variants():
    """Determinant and spectrum tests, then the rank-nine ring."""
    from quartic_modular import mm, mv
    from quartic_relative import Relative

    P = (0, 0, 1, 0, 0, 0, 0, 0, 0, 1)
    A = Relative(True)
    N = A.products(P)
    M = mm(N, N)
    assert tuple(2 * i + j for i, j in zip(P, mv(M, P))) == (
        0,
        0,
        30,
        24,
        24,
        0,
        0,
        0,
        0,
        46,
    )
    assert [(2 * (i == 2) - M[i][2], -M[i][9]) for i in (2, 3)] == [
        (-10, -16),
        (-8, -16),
    ]

    def wzw(a, b, k):
        return range(abs(a - b), min(a + b, 2 * k - a - b) + 1, 2)

    def R(a, b, t, k):
        x = t * (t + 2) - a * (a + 2) - b * (b + 2)
        assert 6 * x % (k + 2) == 0
        return (12 * (a + b - t) + 6 * x // (k + 2)) % 48

    phi = {1: 28, 3: 0}
    for (j, z), expected in zip(
        [(0, 0), (0, 2), (2, 0), (2, 2), (4, 2), (4, 0)],
        [
            [0, 0, 0],
            [36, 36],
            [4, 28, 28, 28],
            [16, 16, 16, 40],
            [0, 0, 0, 24],
            [12, 12, 36, 36],
        ],
    ):
        exps = []
        if j == z == 0:
            exps.append(0)
        for a, b, e in product((1, 3), (1, 3), (0, 1)):
            t = 10 - j if e else j
            w = 2 - z if e else z
            if b < a or t not in wzw(a, b, 10):
                continue
            rho = (R(a, b, t, 10) + R(1, 1, w, 2) + 24) % 48
            if a == b:
                exps.append((rho + 3 * phi[a]) % 48)
            else:
                sq = (2 * rho + 3 * (phi[a] + phi[b])) % 48
                assert sq % 2 == 0
                exps.extend((sq // 2, sq // 2 + 24))
        assert sorted(exps) == expected
    print("All K spectra, exterior dimensions and determinant rows verified.")

    # Ordering 0,p,a,pa,s,ps,t,pt,Y. Distinct simples expanded by repeated labels.
    def act(g, u):
        if u < 4:
            return g ^ u
        if u < 6:
            return u ^ (g & 1)
        if u < 8:
            return u ^ ((g & 1) ^ (g >> 1))
        return 8

    base = {
        (4, 4): [0, 2],
        (4, 6): [8],
        (4, 8): [6, 7],
        (6, 6): [1, 2] + [8] * 6 + [6, 7] * 4,
        (6, 8): [4, 5] + [6, 7] * 6 + [8] * 8,
        (8, 8): [0, 1, 2, 3] + [8] * 12 + [6, 7] * 8,
    }

    def product9(i, j):
        i, j = sorted((i, j))
        if i < 4:
            return [act(i, j)]
        g = (i ^ j) & 1
        return [act(g, u) for u in base[(i & ~1, j & ~1)]]

    def coeffs(terms):
        v = [0] * 9
        for t in terms:
            v[t] += 1
        return v

    for a, b, c in product(range(9), repeat=3):
        assert coeffs(v for u in product9(a, b) for v in product9(u, c)) == coeffs(
            v for u in product9(b, c) for v in product9(a, u)
        )
    assert tuple(
        next(j for j in range(9) if 0 in product9(i, j)) for i in range(9)
    ) == (0, 1, 2, 3, 4, 5, 7, 6, 8)
    print("Rank-nine associativity and duality verified.")


def resolved():
    """Local modules after stacking with Ising of twist exponent 3."""
    for i, spec in (
        (30, (-2 * U, -2 * U, U, U)),
        (34, (-2 * U, -2 * U, -2 * U, 2 * U)),
        (4, (-2 * h * root[12], 2 * h * root[12], O, O)),
    ):
        assert all(E[i][j] == E[0][j] * a for a, j in zip(spec, fixed))
        residues = [[N[i][j][k] for k in fixed] for j in fixed]
        if i == 30:
            assert residues == [[1, 1, 1, 0], [1, 1, 1, 0], [1, 1, 3, 2], [0, 0, 2, 3]]
        else:
            assert all(a % 2 == 0 for row in residues for a in row)
    indices = (
        [(j, 0) for j in even]
        + [(j, 0) for j in odd if j < f[j]]
        + [(j, s) for j in fixed for s in (-1, 1)]
    )
    twists = tuple((T[j] + 3 * (j in odd)) % 48 for j, s in indices)

    def entry(a, b):
        i, s = a
        j, t = b
        if s * t:
            k, l = fixed.index(i), fixed.index(j)
            if k == 3 or l == 3:
                return s * t * 48 * root[12] if k == l else O
            return s * t * 16 * h * root[(36 + 16 * (k + 1) * (l + 1)) % 48]
        if i in odd and j in odd:
            return O
        z = r if i in odd or j in odd else U
        return (1 if s or t else 2) * E[i][j] * z

    V = tuple(tuple(entry(a, b) for b in indices) for a in indices)
    assert len(V) == 37
    G, star = fusion(V, 96 * U)
    # The normalized T is the twist times zeta_48^(-1).
    t = tuple((a - 1) % 48 for a in twists)
    assert all(t[star[i]] == t[i] for i in range(37))
    rows = tuple(tuple(a * root[k] for a, k in zip(row, t)) for row in V)
    for i, j in product(range(37), repeat=2):
        assert dot(rows[i], V[j]) == 96 * root[(-t[i] - t[j]) % 48] * V[i][j]
    assert max(a for M in G for row in M for a in row) == 35
    weights = [
        V[0][i] * V[0][j] * root[(2 * twists[i] - 2 * twists[j]) % 48]
        for i, j in product(range(37), repeat=2)
    ]
    counts = Counter(
        Poly(lin(v, weights)).divide(96**2)
        for v in transpose([row for mat in G for row in mat])
    )
    assert counts == {U: 16, -U: 3, O: 18}


if __name__ == "__main__":
    galois()
    boundary_indicators()
    algebras()
    lattices()
    print("Galois action, indicators, local columns and boundary lattices checked.")
    variants()
    defects()
    resolved()
    print("Four defect orbits; 37-label resolution, maximum 35, indicators 16/3/18.")
