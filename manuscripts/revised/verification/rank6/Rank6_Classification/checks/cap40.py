"""Checks over Q(sqrt(5)) for the real three-plane frames and the cap map.

Run alongside near40.py, charged40.py and assoc40.py with standard Python 3.10 or later.
"""

from itertools import combinations, product

from assoc40 import affine
from near40 import ONE, ZERO, check, eye, mat, mm, tr
from near40 import sqrt5 as r

if not __debug__:
    raise RuntimeError("Run without -O. The checks use assertions.")


def transpose(a):
    return list(map(list, zip(*a)))


def times(m, t):
    return [[t * x for x in row] for row in m]


def add(*pairs):
    maps, coeff = zip(*pairs)
    return [
        [sum(t * v for t, v in zip(coeff, x)) for x in zip(*rs)] for rs in zip(*maps)
    ]


def dp(a, b):
    return sum(x * y for row, col in zip(a, transpose(b)) for x, y in zip(row, col))


def flatten(a):
    return [x for row in a for x in row]


def blocks(n, f):
    return [
        row for i in range(n) for row in map(flatten, zip(*(f(i, j) for j in range(n))))
    ]


def block(a, i, j):
    return [row[3 * j : 3 * j + 3] for row in a[3 * i : 3 * i + 3]]


def vec(q, x):
    a, b, c, d = q
    w, u, v, t = x
    return (
        a * w - b * u - c * v - d * t,
        a * u + b * w + c * t - d * v,
        a * v - b * t + c * w + d * u,
        a * t + b * v - c * u + d * w,
    )


def bar(q):
    a, b, c, d = q
    return a, -b, -c, -d


def rotation(q):
    return transpose([vec(vec(q, t), bar(q))[1:] for t in eye(4)[1:]])


def simplex():
    qs = [None, (1, 0, 0, 0)]
    qs += [
        (-ONE / 4, s * r / 4, t * r / 4, s * t * r / 4)
        for s, t in product([1, -1], repeat=2)
    ]

    def row(i, j):
        if not i or not j:
            return times(eye(3), ONE * (2 if i != j else 5) / 9)
        q = vec(bar(qs[i]), qs[j])
        k = [(2 * ONE * int(h == 0) + 3 * t) / 5 for h, t in enumerate(q)]
        return times(rotation(k), ONE * 5 / 9)

    G = blocks(6, row)
    check(G == transpose(G) == mat(G, G) and tr(G) == 10)
    return G


def anisotropy(G):
    # Gram matrix on 6 copies of the symmetric traceless 3-by-3 space.
    h = add((eye(18), 1), (G, -1))

    def normal(i, j):
        return times(block(h, i, j), ONE * 9 / 4)

    for i, j in combinations(range(6), 2):
        check(mat(normal(i, j), normal(j, i)) == times(eye(3), ONE / 4))
    basis = [[[1, 0, 0], [0, -1, 0], [0, 0, 0]], [[0, 0, 0], [0, 1, 0], [0, 0, -1]]]
    for i, j in combinations(range(3), 2):
        basis.append([[int({i, j} == {a, b}) for b in range(3)] for a in range(3)])

    def transfer(i, j):
        cols = []
        for X in basis:
            Y = mm(normal(i, j), X, normal(j, i))
            check(Y == transpose(Y) and tr(Y) == 0)
            cols.append([Y[0][0], -Y[2][2], Y[0][1], Y[0][2], Y[1][2]])
        return transpose(cols)

    gram = blocks(6, transfer)
    roots = [3 * ONE / 16, 9 * ONE / 8, 15 * ONE / 8]
    verify_poly(gram, roots, [8, 17, 5])
    print("The real rank-eight frame gives the stated anisotropy spectrum.")


def verify_poly(a, roots, mults):
    n = len(a)
    check(sum(mults) == n)
    M = eye(n)
    for x in roots:
        M = mat(M, add((a, 1), (eye(n), -x)))
    check(not any(flatten(M)))
    M = eye(n)
    for k in range(1, len(roots)):
        M = mat(M, a)
        check(tr(M) == sum(n * x**k for x, n in zip(roots, mults)))


def completion(G):
    a2, b2 = (3 - r) ** 2 / 12, 2 * ONE / 3
    ga = (8 - 2 * r) / 9
    H = add((eye(18), 1), (G, -1))
    D2 = add((H, a2), (G, b2))
    Dm = add((H, 1 / a2), (G, 1 / b2))
    x1 = [[-2, 0, 3], [0, 1, 0], [-3, 0, 4]]
    x2 = times(
        [
            [11 - 3 * r, 12 - 6 * r, -15 + 9 * r],
            [-12 - 6 * r, 5 - 3 * r, 15 + 9 * r],
            [-3 - 3 * r, 3 - 3 * r, 8 + 6 * r],
        ],
        ONE / 8,
    )
    x3 = times(
        [
            [8 + 6 * r, 15 - 9 * r, -15 - 9 * r],
            [3 + 3 * r, 11 - 3 * r, -12 - 6 * r],
            [-3 + 3 * r, 12 - 6 * r, 5 - 3 * r],
        ],
        ONE / 8,
    )
    flip = [[1, 0, 0], [0, -1, 0], [0, 0, 1]]
    B = times(
        [[35 - 5 * r, 0, 21 - 3 * r], [0, 17 + 7 * r, 0], [21 - 3 * r, 0, 14 - 2 * r]],
        ONE / 132,
    )
    X = [eye(3), x1, x2, x3, mm(flip, x2, flip), mm(flip, x3, flip)]
    OPS = [
        ("012345", (1, 2, 3)),
        ("012534", (2, 3, 1)),
        ("012453", (3, 1, 2)),
        ("013542", (3, -1, -2)),
        ("013254", (1, -2, -3)),
        ("014352", (-2, 3, -1)),
    ]
    xs = []
    Ts = []
    for p, q in OPS:
        idx = [3 * p.index(str(i)) + abs(a) - 1 for i in range(6) for a in q]
        signs = [1 if t > 0 else -1 for t in q] * 6
        check(
            G
            == [
                [x * y * G[i][j] for j, y in zip(idx, signs)]
                for i, x in zip(idx, signs)
            ]
        )
        Y = [[s * t for t in flatten(X)[i]] for s, i in zip(signs, idx)]
        check(mm(transpose(Y), Y, B) == eye(3))
        check(mm(transpose(Y), H, Y, B) == times(eye(3), 4 * a2 / (9 * ga)))
        xs.append(Y)
        T = mm(Y, B, transpose(Y))
        Ts.append(T)
        for L, R, target in [
            (H, H, 2 * a2 / (9 * ga)),
            (G, G, 5 * b2 / (18 * ga)),
            (H, G, ZERO),
        ]:
            A = mm(L, Y, B, transpose(Y), R)
            check(all(tr(block(A, i, i)) == target for i in range(6)))
    check(add(*[(T, ga) for T in Ts]) == D2)
    for i, j in combinations(range(6), 2):
        check(not any(flatten(mm(transpose(xs[i]), Dm, xs[j]))))
        bridge = mm(transpose(xs[i]), H, xs[j])
        check(
            mm(bridge, B, transpose(bridge), B)
            == times(eye(3), 4 * a2**2 / (81 * ga**2))
        )
    top, off = (56 - 23 * r) / 243, (14 - 5 * r) / 243
    for i, j, k in product(range(6), repeat=3):
        A = block(Ts[j], i, i)
        check(tr(A) == ONE / 2)
        check(ga**2 * dp(A, block(Ts[k], i, i)) == (top if j == k else off))
        check(
            ga**2 * dp(block(Ts[i], j, k), block(Ts[i], k, j))
            == (top if j == k else off)
        )
    print(
        "All six projections satisfy the simultaneous real cap conditions in both directions."
    )
    return Ts


# Realification, using one real 2-by-2 block for each complex scalar.
def realify(array):
    def line(a):
        x, y = a if isinstance(a, tuple) else (a, ZERO)
        return [[x, -y], [y, x]]

    return [
        row for values in array for row in map(flatten, zip(*(line(a) for a in values)))
    ]


def connection():
    # The environment basis is changed by diag(sqrt(3),1,1,sqrt(3)).
    # All coefficients now belong to Q(i,sqrt(5)), with the sqrt(2)
    # factors left out until the final output similarity.
    Lx = times(realify([[-1, 0], [0, -1], [1, 0], [0, 1]]), ONE / 2)
    I = (0, 1)
    Ly = times(realify([[I, 0], [0, I], [I, 0], [0, I]]), ONE / 2)
    Lz = realify([[0, 0], [1, 0], [0, 1], [0, 0]])
    Ls = [Lx, Ly, Lz]
    metric = [[s * v for v in row] for row, s in zip(eye(8), [3, 3, 1, 1, 1, 1, 3, 3])]
    for a, b in product(range(3), repeat=2):
        val = mm(transpose(Ls[a]), metric, Ls[b])
        check(add((val, 1), (transpose(val), 1)) == times(eye(4), 2 * int(a == b)))
        check(tr(val) == 4 * int(a == b))
        check(sum(val[k + 1][k] for k in (0, 2)) == 0)
    check(
        add(*[(mat(L, transpose(L)), 2) for L in Ls])
        == [
            [(3 if j in range(2, 6) else 1) * v for v in row]
            for j, row in enumerate(eye(8))
        ]
    )

    M1 = times(
        realify([[r, 0, 1, 0], [0, r, 0, -3], [-3, 0, r, 0], [0, 1, 0, r]]), ONE / 4
    )
    alpha = (16 * r, 6)
    eps = (16 * r, -18)
    beta = (-3 - r, r - 3)
    eta = (9 + 3 * r, 9 - 3 * r)
    chi = (-4, -2 * r)
    delta = (3 * r - 15, 15 + 3 * r)

    def term(a, n=1, conj=True):
        x, y = a
        return n * x, (-n if conj else n) * y

    M2 = times(
        realify(
            [
                [alpha, beta, chi, delta],
                [term(beta, -3), eps, eta, term(chi, -3, False)],
                [term(chi, -3), term(eta, -1), term(eps), term(beta, 3, False)],
                [term(delta, -1), term(chi), term(beta, -1), term(alpha)],
            ]
        ),
        ONE / 64,
    )

    def twist(M, sgns):
        return [[x * s * t for x, t in zip(row, sgns)] for row, s in zip(M, sgns)]

    conj = twist(M2, [1, -1] * 4)
    diag = [1, 1, -1, -1] * 2
    ms = [eye(8), M1, M2, twist(conj, diag), conj, twist(M2, diag)]
    for i, M in enumerate(ms):
        check(mm(transpose(M), metric, M) == times(metric, ONE if i == 0 else ONE / 2))
    return [[mat(M, L) for L in Ls] for M in ms], metric


def row_rank(rows):
    return len(rows[0]) - len(
        affine([dict(enumerate(t)) for t in rows], len(rows[0]))[1]
    )


def cp(G, Ts):
    L, metric = connection()
    maps = {}
    for i, j in product(range(6), repeat=2):
        maps[i, j] = [
            mm(transpose(L[i][a]), metric, L[j][b])
            for a, b in product(range(3), repeat=2)
        ]
        if j > i:
            basis = [block(G, i, j)] + [
                mat(block(G, i, k), block(G, k, j)) for k in range(6) if k not in (i, j)
            ]
            rows = list(zip(*(flatten(t) for t in maps[i, j])))
            span = [flatten(t) for t in basis]
            check(row_rank(span) == row_rank(rows) == row_rank(rows + span) == 4)
    print("All 15 off-diagonal cap spaces are realized. The real rank is 66.")

    def image(T, i, j):
        # Conjugate rho by the diagonal output scaling, so the i,j
        # block has weight s_i^2 instead of s_i*s_j.
        s = 2 if i else 1
        return add(*zip(maps[i, j], [s * x for x in flatten(block(T, i, j))]))

    roots = [(39 - 15 * r) / 88, (21 - 3 * r) / 22, (17 + 7 * r) / 44]
    for T in Ts:
        A = blocks(6, lambda i, j, T=T: image(T, i, j))
        verify_poly(A, roots, [8, 4, 12])  # realification doubles all multiplicities
    print("All six seed images have the claimed full-rank spectrum.")


if __name__ == "__main__":
    G = simplex()
    anisotropy(G)
    Ts = completion(G)
    cp(G, Ts)
