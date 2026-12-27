"""Exact Klein braid calculations, over Q(zeta_24) via kmor.py.

The checks use the triangular gauges of Tuba--Wenzl.
No braid classification is used.
"""

from itertools import combinations, product

import kmor as k

if not __debug__:
    raise RuntimeError("Run without -O. The checks use assertions.")


class F(tuple):
    def __new__(cls, x):
        return super().__new__(cls, x if isinstance(x, tuple) else k.rational(x))

    def __bool__(x):
        return x != k.zero

    def __add__(x, y):
        return F(k.add(x, F(y)))

    __radd__ = __add__

    def __neg__(x):
        return F(k.scale(x, -1))

    def __sub__(x, y):
        return x + (-y)

    def __rsub__(x, y):
        return -x + y

    def __mul__(x, y):
        return F(k.mul(x, F(y)))

    __rmul__ = __mul__

    def __truediv__(x, y):
        return F(k.mul(x, k.inv(F(y))))

    def __rtruediv__(x, y):
        return F(y) / x

    def __repr__(x):
        return " ".join(f"{a}z^{i}" for i, a in enumerate(x) if a) or "0"


def z(n):
    return F(k.zeta(n))


one, zero = z(0), F(0)
i, r = z(6), F(k.sqrt2)
dim = list(map(F, k.dims))
T, N = k.T, k.N
even = {9: 8, 10: 16, 16: 3, 19: 21}
odd = {2: 15, 3: 9, 5: 3, 6: 9, 17: 18, 19: 0}
blocks2 = {
    3: [(8, 16)],
    5: [(8,), (16,)],
    6: [(3, 21)],
    9: [(8, 3, 21)],
    10: [(16, 3, 21)],
    16: [(21,)],
    17: [(8, 16, 3)],
    18: [(8, 16, 21)],
    19: [(3,)],
    22: [tuple(even.values())],
    23: [tuple(even.values())],
}
blocks4 = {
    7: [(15, 9, 3), (9,)],
    20: [(3, 9, 18, 9, 15, 0)],
    21: 2 * [(18, 0)],
    24: [(15, 9, 18, 0)],
    25: [(3, 9, 18, 0)],
}


def row_reduce(rows):
    a = [list(map(F, row)) for row in rows]
    p = []
    for c in range(len(a[0])):
        h = len(p)
        j = next((j for j in range(h, len(a)) if a[j][c]), None)
        if j is None:
            continue
        p.append(c)
        a[h], a[j] = a[j], a[h]
        a[h] = [x / a[h][c] for x in a[h]]
        for j in range(len(a)):
            if h != j and a[j][c]:
                a[j] = [x - a[j][c] * y for x, y in zip(a[j], a[h])]
    return a[: len(p)], p


def mat(n, f):
    return [[F(f(a, b)) for b in range(n)] for a in range(n)]


def diag(v):
    return mat(len(v), lambda a, b: v[a] if a == b else 0)


def inv(a):
    n = len(a)
    g, p = row_reduce([x + y for x, y in zip(a, diag([1] * n))])
    assert p == list(range(n))
    return [r[n:] for r in g]


def scale(a, c):
    return [[c * x for x in row] for row in a]


def add(a, b):
    return [[x + y for x, y in zip(r, s)] for r, s in zip(a, b)]


def mul(a, b, *cs):
    for b0 in (b, *cs):
        a = [[sum(x * y for x, y in zip(r, s)) for s in zip(*b0)] for r in a]
    return a


def trace(a):
    return sum(row[j] for j, row in enumerate(a))


def tensor(a, b):
    n = len(b)
    return mat(len(a) * n, lambda u, v: a[u // n][v // n] * b[u % n][v % n])


def direct(ms):
    ids = [(j, u) for j, m in enumerate(ms) for u in range(len(m))]
    return [[ms[j][u][v] if j == l else zero for l, v in ids] for j, u in ids]


def triangular(e, sign=1):
    w = list(map(z, e))
    if len(w) == 1:
        return [w], [w]
    if len(w) == 2:
        a, b = w
        return [[a, a], [zero, b]], [[b, zero], [-b, a]]
    if len(w) == 3:
        a, b, c = w
        h = a * c / b + b
        return [[a, h, b], [zero, b, b], [zero, zero, c]], [
            [c, zero, zero],
            [-b, b, zero],
            [b, -h, a],
        ]
    if len(w) == 6:
        assert e == tuple((j + l) % 24 for j in (0, 6) for l in (3, 9, 18))
        return tuple(
            tensor(a, b) for a, b in zip(triangular((0, 6)), triangular((3, 9, 18)))
        )
    a, b, c, d = w
    h = sign * z((e[1] + e[2] - e[0] - e[3]) // 2)
    assert h * h == b * c / (a * d)
    u = one + 1 / h + 1 / (h * h)
    return (
        [
            [a, u * b, u * c, d],
            [zero, b, (one + 1 / h) * c, d],
            [zero, zero, c, d],
            [zero, zero, zero, d],
        ],
        [
            [d, zero, zero, zero],
            [-c, c, zero, zero],
            [h * b, -(h + 1) * b, b, zero],
            [-h * h * h * a, (h * h + h + 1) * h * a, -(h * h + h + 1) * a, a],
        ],
    )


def model(e, phase):
    for sign in (1, -1):
        a, b = triangular(e, sign)
        assert mul(a, b, a) == mul(b, a, b)
        u = mul(a, b)
        if mul(u, u, u) != diag([z(phase)] * len(e)):
            continue
        # Diagonalize the first braid with unit upper triangular matrix.
        # In degree six use the tensor diagonalization.
        if len(e) == 6:
            both = [model((0, 6), 6), model((3, 9, 18), 12)]
            b1 = tensor(both[0][1], both[1][1])
        else:
            w = diag([1] * len(e))
            for j in range(len(e)):
                for l in reversed(range(j)):
                    w[l][j] = sum(a[l][m] * w[m][j] for m in range(l + 1, j + 1)) / (
                        a[j][j] - a[l][l]
                    )
            b1 = mul(inv(w), b, w)
        a1 = diag(list(map(z, e)))
        assert mul(a1, b1, a1) == mul(b1, a1, b1)
        return a1, b1
    raise AssertionError("No model")


def possibilities(e, phase):
    """Partition a crossing spectrum by necessary determinant tests."""
    if not e:
        return {()}
    h = set()
    for n in range(1, len(e) + 1):
        for tail in combinations(e[1:], n - 1):
            part = (e[0],) + tail
            s = sum(part)
            if n < 6 and len(set(part)) < n:
                continue
            if (6 * s - n * phase) % 24:
                continue
            if n == 2 and (3 * s + 12 - phase) % 24:
                continue
            if n == 3 and (2 * s - phase) % 24:
                continue
            if n == 4 and (3 * s - 2 * phase) % 24:
                continue
            rest = list(e)
            for a in part:
                rest.remove(a)
            for q in possibilities(rest, phase):
                h.add(tuple(sorted(q + (part,))))
    return h


def inputs(v, phases, parts):
    assert [int(j in phases) for j in k.R] == N[v][v]
    for j, e in phases.items():
        assert F(k.indicator(v, 2, j)) * z(T[j] - T[v]) == z(e)
    m = {}
    for y in k.R:
        spectrum = [e for j, e in phases.items() for _ in range(N[j][v][y])]
        if not spectrum:
            continue
        assert sorted(spectrum) == sorted(e for part in parts[y] for e in part)
        phase = (T[y] - 3 * T[v]) % 24
        allowed = {tuple(sorted(tuple(sorted(part)) for part in parts[y]))}
        if v == 2 and y == 22:
            allowed.add(((3, 21), (8, 16)))
        assert possibilities(sorted(spectrum), phase) == allowed
        a, b = map(direct, zip(*(model(part, phase) for part in parts[y])))
        u = mul(a, b)
        m[y] = (a, b, u, inv(u))
    assert m.keys() == parts.keys()
    return m


def space(m, y, e):
    return [j for j, row in enumerate(m[y][0]) if row[j] == z(e)]


def projectors(m, phases):
    return {
        e: {
            y: diag([int(j in space(m, y, e)) for j in range(len(m[y][0]))])
            for y in m
            if space(m, y, e)
        }
        for e in set(phases.values())
    }


def overlap(m, p, q):
    return sum(
        dim[y] * trace(mul(p[y], m[y][2], q[y], m[y][3])) for y in p.keys() & q.keys()
    )


def odd_split(m):
    p = projectors(m, odd)
    base = {y: f for y, f in p[9].items() if y not in (7, 20) and N[3][4][y]}
    dirs = []
    for y in (7, 20):
        x, a = space(m, y, 9)
        n = len(m[y][0])

        def E(u, v, n=n):
            return mat(n, lambda j, l: int((u, v) == (j, l)))

        base[y] = E(a, a)
        dirs.extend(
            [{y: t} for t in (add(E(x, x), scale(E(a, a), -1)), E(x, a), E(a, x))]
        )
    rows = []
    for j, e in odd.items():
        if e != 9:
            for rev in (0, 1):

                def pair(f, e=e, rev=rev):
                    return overlap(m, f, p[e]) if rev else overlap(m, p[e], f)

                rows.append(
                    [pair(f) for f in dirs] + [dim[3] * dim[j] / dim[4] - pair(base)]
                )
    g, piv = row_reduce(rows)
    assert piv == [0, 3, 4]
    assert g == [
        [one, zero, zero, zero, zero, zero, one / 2],
        [zero, zero, zero, one, zero, zero, one],
        [zero, zero, zero, zero, one, (one - i) * (one - r) / 2, zero],
    ]
    for f, c in zip(dirs, [one / 2, one / 2, one / 2, one, zero, zero]):
        (y,) = f
        base[y] = add(base[y], scale(f[y], c))
    out = {j: p[e] for j, e in odd.items()}
    out[3] = base
    out[6] = {
        y: add(v, scale(base[y], -1)) if y in base else v for y, v in p[9].items()
    }
    return out


def fermion(m):
    p, b = m[23][1], m[22][1]
    pi, bi = inv(p), inv(b)
    r4 = range(4)
    ij = [(x, y) for x, y in product(r4, repeat=2) if x != y] + [(0, 0)]

    def index(x, y):
        return ij.index((x, y)) if x != y else 12

    rows = []
    for x, y in product(r4, repeat=2):
        row = [zero] * 13
        for t in r4:
            row[index(x, t)] += b[x][t] * pi[t][y]
            row[index(t, y)] += p[x][t] * bi[t][y]
        rows.append(row)
    g, piv = row_reduce(rows)
    assert piv == list(range(8))
    s = z(2) + z(-2)
    a = s / 3
    d = i * (s - 2 * r + r * s - 1) / 3
    e = i * (s - 2 * r - r * s + 1) / 3
    assert g[1] == [zero, one] + [zero] * 8 + [-a, zero, -d]
    assert g[4] == [zero] * 4 + [one] + [zero] * 4 + [a, zero, zero, -e]

    def residual(x):
        w = [one, x, (d + e * x) / 2, 2 * a * x / (e * x - d)]
        u = [w[y] / w[t] for t, y in ij]
        return [sum(a * b for a, b in zip(row, u)) for row in rows]

    assert not any(residual(i) + residual(-i))
    assert len(row_reduce([residual(F(t)) for t in (1, 2, 3)])[1]) == 3
    print("Fermion equations have exactly the two stated projective solutions.")


def check_traces(v, m, p):
    for y, (a, b, u, ui) in m.items():
        for j, f in p.items():
            if y in f:
                assert trace(f[y]) == F(N[j][v][y])
                assert mul(f[y], f[y]) == f[y]
            else:
                assert not N[j][v][y]
    for j, l in product(p, repeat=2):
        assert overlap(m, p[j], p[l]) == dim[j] * dim[l] / dim[v]
    print(f"All {len(p) ** 2} partial traces at label {v}.")


def even_traces(m):
    sp = projectors(m, even)
    checks = {j: sp[e] for j, e in even.items()}
    check_traces(2, m, checks)
    a, b, t, ti = m[22]
    s = z(2) + z(-2)
    assert (
        trace(mul(sp[8][22], t, sp[3][22], ti))
        == -6 + 9 * r / 2 + 5 * s - 7 * r * s / 2
    )
    assert -6 + 9 * r / 2 + 5 * s - 7 * r * s / 2
    a, b, _, _ = m[9]
    assert trace(mul(a, inv(b))) == 2 - r
    a, b, _, _ = m[17]
    u = k.gal(trace(mul(a, a, a, inv(b))), 5)
    assert k.mul(u, k.conj(u)) == 6 + 4 * r
    print("Excluded split at 22. Infinite-order traces at 9 and 17.")


def extend(m, p):
    for y in (0, 1, 17, 19):
        sectors = {w: N[w][4][y] for w in m if N[w][4][y]}
        assert sectors == ({7: 1} if y in (0, 1) else {24: 1, 25: 1})
        joint = {(j, l): 0 for j, l in product(p, repeat=2)}
        for w in sectors:
            a, b, _, _ = m[w]
            c = scale(a, zero)
            for j in p:
                if not N[j][4][w]:
                    continue
                assert N[j][4][w] == 1
                choices = [l for l in p if N[j][l][y]]
                if len(choices) > 1:
                    choices = [
                        l
                        for l in choices
                        if not (2 * (odd[l] + T[w]) - T[j] - T[y]) % 24
                    ]
                (l,) = choices
                joint[j, l] += 1
                c = add(c, scale(p[j][w], z(odd[l])))
            assert mul(c, a) == mul(a, c) and mul(b, c, b) == mul(c, b, c)
            d = mul(a, b, c)
            assert mul(d, d, d, d) == diag([z(T[y] - 4 * T[4])] * len(d))
        assert all(joint[j, l] == N[j][l][y] for j, l in joint)
    print("Four-strand extensions at 0, 1, 17, 19.")


if __name__ == "__main__":
    m = inputs(2, even, blocks2)
    even_traces(m)
    fermion(m)
    n = inputs(4, odd, blocks4)
    p = odd_split(n)
    check_traces(4, n, p)
    extend(n, p)
