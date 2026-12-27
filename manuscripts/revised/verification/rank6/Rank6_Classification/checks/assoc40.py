"""Linear and cubic checks for the balanced unitary tensor.

Run next to near40.py and charged40.py with Python 3.10 or later.
Every algebraic number is computed in Q(z_30,u), using i times the
real cubic traces to avoid adjoining an unnecessary square root.
"""

from itertools import product

from charged40 import (
    ONE,
    ZERO,
    G,
    X,
    a,
    bar,
    check,
    d,
    equations,
    kap,
    omega,
    q,
    sqrt5,
    types,
    u,
)

if not __debug__:
    raise RuntimeError("Run without -O. The checks use assertions.")


def affine(rows, n):
    """Solve a sparse linear family. Return point and basis of directions."""
    pivots = {}
    for original in rows:
        row = {i: v for i, v in original.items() if v}
        while row:
            t = min(row)
            check(t < n, "inconsistent")
            z = row[t]
            if t not in pivots:
                pivots[t] = {i: v / z for i, v in row.items()}
                break
            for i, v in pivots[t].items():
                b = row.get(i, ZERO) - z * v
                if b:
                    row[i] = b
                else:
                    row.pop(i, None)

    def solve(j):
        r = [ZERO] * n + [-ONE if j == n else ZERO]
        if j < n:
            r[j] = ONE
        for t, row in sorted(pivots.items(), reverse=True):
            r[t] = -sum((v * r[i] for i, v in row.items() if i != t and r[i]), ZERO)
        return r[:-1]

    return solve(n), [solve(i) for i in range(n) if i not in pivots]


def minimum():
    rows, cols = equations([2] * 4)
    n = len(cols)
    z, dirs = affine(rows, n)
    check(n == 50 and len(dirs) == 3)

    def inner(f, g):
        return sum((2 - (A == B)) * bar(f[i]) * g[i] for (A, B, j), i in cols.items())

    gram = [
        {
            0: inner(t, dirs[0]),
            1: inner(t, dirs[1]),
            2: inner(t, dirs[2]),
            3: inner(t, z),
        }
        for t in dirs
    ]
    coeff, nil = affine(gram, 3)
    check(not nil)
    y = [x - sum(t[i] * c for t, c in zip(dirs, coeff)) for i, x in enumerate(z)]
    check(all(inner(t, y) == 0 for t in dirs))
    for row in rows:
        check(sum(v * y[i] for i, v in row.items() if i < n) == row.get(n, 0))
    check(inner(y, y) / 4 == 4 - 8 / d)

    def xx(A, B, j):
        return y[cols[min(A, B), max(A, B), j]]

    C = [[[xx(A, B, j) / 2 for B in types] for A in types] for j in G]
    for A, B, j in product(types, types, G):
        check(bar(xx(A, B, j)) == a[j] * xx(A, B, -j % 5))
        check(
            sum(bar(C[j][D][A]) * C[j][D][B] for D in types)
            == ONE * int(A == B) / 5 - 2 * int(j == 0) / d
        )
        check(C[0][A][B] == 1 - 2 / sqrt5 - int(A == B ^ 1) / sqrt5)
    print(
        "Balanced contraction system has rank 47. The minimum saturates all five Grams."
    )
    return C


def cubic(C):
    s = -1 - 2 * X
    ia = u - 1 / u
    i3 = omega - 1 / omega
    r = sqrt5
    check(s * s == 15 - 6 * r and ia * ia == (s - 3 * r) / 2 and i3 * i3 == -3)
    l0 = i3 * (14 * r - 33) / 180
    dl = i3 * s * (4 + r) / 540
    a1 = ia * (5 - 2 * r - s) / 180
    a2 = ia * (5 - r + (r - 1) * s) / 360
    base = [
        2 * i3 * (r - 2) / 15,
        l0 - dl + a1,
        l0 + dl + a2,
        l0 + dl - a2,
        l0 - dl - a1,
        i3 * ((2 - r) / 30 - s / 270),
        i3 * ((2 - r) / 30 + s / 270),
    ]
    perms = ["0123456", "0432156", "0314265", "0241365"]
    reps = [(0, 0), (0, 1), (0, 2), (0, 3), (0, 4), (1, 2), (1, 3)]

    for j in types:
        x = [2 * C[g][j][j] for g in G]
        y = [
            sum(q ** (g * h % 5) * x[h] for h in G) / (kap[j] * sqrt5 * a[g]) for g in G
        ]
        sign = 1 if j < 2 else -1
        check(y[0] == 1 - 2 / r + sign * i3 * (r - 2) / 3)
        A = [(2 * f - t) / 6 for f, t in zip(x, y)]
        B = [(2 * t - f) / 6 for f, t in zip(x, y)]
        target = [
            [q ** (-h * k % 5) * (A[k] * A[h] + A[k] * B[h] + B[k] * A[h]) for k in G]
            for h in G
        ]
        vals = {
            (i, t): -sum(
                q ** (2 * (h - i) * (k - t) % 5) * target[h][k]
                for h, k in product(G, repeat=2)
            )
            / (5 * kap[j])
            for i, t in product(G, repeat=2)
        }
        for (i, t), value in vals.items():
            check(value == -bar(value) == vals[t, i] == vals[-i % 5, (t - i) % 5])
        check([vals[key] for key in reps] == [sign * base[int(t)] for t in perms[j]])
        check(sum(vals.values()) == -sign * i3 * (5 - 2 * r) / 3)
    print("All crossed traces and 100 cubic targets agree with the radical formulas.")


def quartic():
    i0 = 8 * (8 - 1 / d) ** 2
    t, p, r = 90, 72 - 36 / d, 54
    s = i0 - t - 3 * p - 3 * r
    check(t + p - r - s == 64 - 16 / d - 8 / d**2)
    check(t - p - r + s == 8 + 16 / d + 8 / d**2)
    check(t - 3 * p + 3 * r - s == -8 + 128 / d - 8 / d**2)
    # A single signed orbit in rotation mode xi^-1. Here all c_i
    # equal the rotation eigenvalue, so the multipliers are signs.
    data = {(4, 4, 6, 7): 1}
    pending = list(data)
    while pending:
        i = pending.pop()
        r, s, t, u = i
        rel = [
            ((s, t ^ 1, r ^ 1, u), 1 + r + t),
            ((t ^ 1, u ^ 1, r ^ 1, s ^ 1), sum(i)),
            ((t, s ^ 1, r, u ^ 1), s + u),
        ]
        for k, n in rel:
            z = (-1) ** n * data[i]
            if k in data:
                check(data[k] == z)
            else:
                data[k] = z
                pending.append(k)
    check(len(data) == 24)
    pairs = list(product(range(4, 8), repeat=2))
    gram = {
        (y, r, u, z): -sum(
            data.get((p, y, v, r), 0) * data.get((p, u, v, z), 0) for p, v in pairs
        )
        for (y, r), (u, z) in product(pairs, repeat=2)
    }
    check(sum(x * gram[z, r, u, y] for (y, r, u, z), x in gram.items()) == -16)
    print("Quartic identities and the homogeneous negative example verified.")


if __name__ == "__main__":
    cubic(minimum())
    quartic()
