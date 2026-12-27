"""Integral tables and extensions of rank five by a single simple.

Run from the source directory with python3 -B -E -S checks/integral.py rings.json.
The enumeration does not read any list of rings. The final lookup compares
whole multiplication tensors up to unit-preserving relabelling.
"""

import json
import sys
from collections import Counter
from functools import lru_cache
from itertools import combinations, permutations, product
from math import gcd, isqrt, lcm
from pathlib import Path

if not __debug__:
    raise RuntimeError("Run with assertions enabled")


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def profiles(k, lo, u=1, v=1):
    if k == 1:
        if v % u == 0 and v >= lo * u:
            yield (v // u,)
        return
    for a in range(max(lo, v // u + 1), k * v // u + 1):
        for tail in profiles(k - 1, a, a * u - v, a * v):
            yield (a, *tail)


def parts(n, lo=1):
    if n == 0:
        yield ()
    for a in range(lo, n + 1):
        for tail in parts(n - a, a):
            yield (a, *tail)


def splits(p):
    c = Counter(p[:-1])
    for partition in product(*(parts(m) for m in c.values())):
        yield sorted(
            [(f, m) for f, part in zip(c, partition) for m in part],
            key=lambda t: t[0] * t[1],
        )


def eliminate(mat, size):
    """Integer elimination on size unknowns. Keep the remaining columns as right sides."""
    piv, free = [], []
    for j in range(size):
        h = len(piv)
        i = next((i for i in range(h, len(mat)) if mat[i][j]), None)
        if i is None:
            free.append(j)
            continue
        mat[h], mat[i] = mat[i], mat[h]
        r = mat[h]
        for i, s in enumerate(mat):
            if i != h and s[j]:
                t = [r[j] * x - s[j] * y for x, y in zip(s, r)]
                g = gcd(*t) or 1
                mat[i] = [x // g for x in t]
        piv.append(j)
    L = lcm(1, *(mat[i][j] for i, j in enumerate(piv)))
    for i, j in enumerate(piv):
        mat[i] = [x * (L // mat[i][j]) for x in mat[i]]
    return piv, free, L, mat


@lru_cache(None)
def extensions(rows, f, m, size):
    """Next aggregate w has w[0]=m and dot(w,w)=mf."""
    piv, free, b, mat = eliminate([[*w[1:], -m * w[0]] for w in rows], size)
    assert len(piv) == len(rows)
    affine = [tuple(-r[j] for j in free) + (r[-1],) for r in mat]
    v = [r[-2] if free else 0 for r in affine]
    A = b * b + dot(v, v)
    # Symmetry of the previous rows under column signs and permutations
    cols = [tuple(w[j + 1] for w in rows) for j in range(size)]
    n = m * (f - m)
    out = []

    def search(x, rem):
        k = len(x)
        if k + 1 < len(free):
            h = isqrt(rem)
            key = cols[free[k]]
            lo = max(
                [0 if not any(key) else -h]
                + [a for i, a in enumerate(x) if cols[free[i]] == key]
            )
            for a in range(lo, h + 1):
                search(x + [a], rem - a * a)
            return
        # Pivot coordinates are (u+tv)/b, t the last free coordinate
        u = [r[-1] for r in affine]
        for j, h in enumerate(x):
            for i, r in enumerate(affine):
                u[i] += h * r[j]
        B, C = dot(u, v), dot(u, u) - b * b * rem
        disc = B * B - A * C
        if disc < 0 or isqrt(disc) ** 2 != disc:
            return
        for root in {-B - isqrt(disc), -B + isqrt(disc)}:
            if root % A or (not free and root):
                continue
            t = root // A
            z = [a + t * c for a, c in zip(u, v)]
            if any(a % b for a in z):
                continue
            w = [0] * size
            for j, a in zip(free, x + [t]):
                w[j] = a
            for j, a in zip(piv, z):
                w[j] = a // b
            if any(a < 0 and not any(c) for c, a in zip(cols, w)):
                continue
            if any(
                cols[i] == cols[j] and w[i] > w[j]
                for i, j in combinations(range(size), 2)
            ):
                continue
            out.append((m, *w))

    if n >= 0:
        search([], n)
    return tuple(out)


def embeddings(D, blocks, size, rows=()):
    if len(rows) < len(blocks):
        for w in extensions(rows, *blocks[len(rows)], size):
            yield from embeddings(D, blocks, size, rows + (w,))
        return
    scales = tuple(-D // f for f, m in blocks)
    fp = tuple(dot(c, scales) for c in zip(*rows))
    if all(fp[1:]):
        d = (1, *(abs(x) for x in fp[1:]))
        assert dot(d, d) == D
        tags = (1, *fp[1:])
        yield d, tuple(tuple(-x if y < 0 else x for x, y in zip(w, tags)) for w in rows)


def restrictions(i, D, d, blocks, rows, singleton=False):
    """Compressed S, row i. Omit vacuum coordinate v0."""
    f, m = blocks[i]
    # In the singleton extension the two dimension rows restrict to d.
    mult = 2 if singleton else 1
    alpha = m * (D // f)
    v0 = mult * alpha
    non_diag = []
    for j, (g, n) in enumerate(blocks):
        if j != i:
            step = m * D // gcd(m * g, n * f)
            h = isqrt((m * D * D - 1) // n) // step
            non_diag.append((j, n, range(-h * step, h * step + 1, step)))
    cols = list(zip(*rows))
    upper = [
        D * (sum(c) + mult * x - 2 * int(singleton and j == 0))
        for j, (c, x) in enumerate(zip(cols, d))
    ]
    v = [0] * len(blocks)
    for xs in product(*(ran for j, n, ran in non_diag)):
        s, norm = m * D - v0, mult * alpha * alpha
        for (j, n, _), a in zip(non_diag, xs):
            v[j] = a
            s -= n * a
            norm += n * a * a
        if s % alpha:
            continue
        v[i] = s // m
        if 2 * (norm + s * v[i]) > m * D * (D + v[i]):
            continue
        dr = [x * v0 + dot(v, c) for c, x in zip(cols, d)]
        if all(z % D == 0 and 0 <= z <= b for z, b in zip(dr, upper)):
            yield tuple(v), tuple(z // D for z in dr)


def admissible_rows(D, d, b, w, line, singleton=False):
    """All simultaneous choices of compressed S rows and restrictions."""
    opts = {}
    for i in sorted(range(len(b)), key=lambda j: -b[j][0]):
        opts[i] = list(restrictions(i, D, d, b, w, singleton))
        if not opts[i]:
            return
    order = sorted(opts, key=lambda i: len(opts[i]))

    def sub(y, avail):
        if len(y) == len(b):
            yield tuple(y[i] for i in range(len(b)))
            return
        i = order[len(y)]
        f, m = b[i]
        for v, r in opts[i]:
            if any(b[j][1] * v[j] != m * row[0][i] for j, row in y.items()):
                continue
            left = [h - 2 * (D // f) * a for h, a in zip(avail, r[1:])]
            if min(left) >= 0:
                yield from sub(y | {i: (v, r)}, left)

    cap = [2 * D // line[i] if i in line else D * d[i] for i in range(len(d))]
    yield from sub({}, cap[1:])


def admissible(window, D, d, a):
    b = sum(d[j] ** 2 for j in a)
    return b in window[len(a)] and D % b == 0


def second(blocks, rows, opts):
    odd = [w[1:] for w, (f, m) in zip(rows, blocks) if f % 2]
    return any(all(dot(w, t) == 0 for w in odd) for t in product(*opts))


def subrings(N, dual):
    I = range(len(N))
    for k in range(1, len(N) - 1):
        for subset in combinations(I[1:], k):
            a = (0, *subset)
            if all(dual[i] in a for i in a) and all(
                not N[i][j][h] for i in a for j in a for h in I if h not in a
            ):
                yield a


def fixed_lines(d, N, singleton=False):
    for i in range(1, len(N)):
        if d[i] == 1 and (singleton or any(N[i][j][j] for j in range(len(N)))):
            j, k = i, 1
            while j:
                j, k = N[i][j].index(1), k + 1
            yield i, k


def casimir(N):
    I = range(len(N))
    return [[sum(dot(A[i], A[j]) for A in N) for j in I] for i in I]


def shift(C, x, g):
    return tuple(dot(r, x) - g * a for r, a in zip(C, x))


def sphere(x, rem, bounds):
    i = len(x)
    h = min(isqrt(rem), bounds[i])
    if i == len(bounds) - 1:
        if h * h == rem:
            for t in {h, -h}:
                yield (*x, t)
        return
    for t in range(-h, h + 1):
        yield from sphere((*x, t), rem - t * t, bounds)


def decompose(w, f, C, N, d):
    """Split w/f into primitive rational idempotents supported at f."""
    I = range(len(w))
    for m in range(1, w[0] // 2 + 1):
        for u in sphere((m,), m * (f - m), [m * x for x in d]):
            if dot(w, u) != m * f or any(shift(C, u, f)):
                continue
            if any(
                sum(u[i] * u[j] * N[i][j][k] for i in I for j in I) != f * u[k]
                for k in I
            ):
                continue
            yield (f, m), u  # minimal rank
            yield from decompose(tuple(a - b for a, b in zip(w, u)), f, C, N, d)
            return
    yield (f, w[0]), w


def orbits(p, C, N, d):
    for f, m in Counter(p).items():
        w, r = (1,) + (0,) * (len(d) - 1), 1
        for g in set(p) - {f}:
            w, r = shift(C, w, g), r * (f - g)
        assert all(f * x % r == 0 for x in w)
        w = tuple(f * x // r for x in w)
        assert w[0] == m and dot(w, w) == f * m
        for block, u in decompose(w, f, C, N, d):
            if u != tuple(d):
                yield block, u


def duals(cols):
    I = range(len(cols))
    at = {x: [] for x in cols}
    for i, x in enumerate(cols):
        at[x].append(i)

    def pairings(ids):
        if not ids:
            yield {}
            return
        a = ids[0]
        for k, b in enumerate(ids):
            nxt = ids[1:] if k == 0 else ids[1:k] + ids[k + 1 :]
            for q in pairings(nxt):
                yield {**q, a: b, b: a}

    for parts in product(*(pairings(group) for group in at.values())):
        u = {i: j for p in parts for i, j in p.items()}
        if u[0]:
            continue
        yield tuple(u[i] for i in I)


def systems(D, b, d, w):
    """Possible product slices T[i,j,:], using every singleton row."""
    R = range(1, len(d))
    pairs = [(i, j) for i in R for j in R if j >= i]
    cols = list(zip(d, *w))
    t = tuple(map(sum, cols))
    rows = [d] + [v for (f, m), v in zip(b, w) if m == 1]
    order = sorted(R, key=lambda i: -d[i])
    pivots, free, L, mat = eliminate(
        [
            [r[j] for j in order] + [int(i == j) for j in range(len(rows))]
            for i, r in enumerate(rows)
        ],
        len(R),
    )
    constants = [r[len(R) :] for r in mat]
    coeffs = [[a[j] for j in free] for a in mat]
    other = [(f, m, v) for (f, m), v in zip(b, w) if m > 1]
    opts = {}
    for i, j in sorted(pairs, key=lambda ij: d[ij[0]] * d[ij[1]]):
        h = min(d[i], d[j])
        opt = {}
        for e in [0, 1] if cols[i] == cols[j] else [0]:
            rhs = [r[i] * r[j] - e for r in rows]
            base = [dot(u, rhs) for u in constants]
            if any(base[len(pivots) :]):
                continue
            xs = []
            cap = [
                min(h, d[a], (d[i] * d[j] - e) // d[a], t[a] if e else h) for a in order
            ]
            for z in product(*(range(cap[k] + 1) for k in free)):
                values = [0] * len(d)
                values[0] = e
                for k, a in zip(free, z):
                    values[order[k]] = a
                for k, u, v in zip(pivots, base, coeffs):
                    r = u - dot(v, z)
                    if r < 0 or r > L * cap[k] or r % L:
                        break
                    values[order[k]] = r // L
                else:
                    if e:
                        a = [dot(v, values) for f, m, v in other]
                        if any((r < 0 or 0 < r < m for r, (f, m, v) in zip(a, other))):
                            continue
                    xs.append(tuple(values))
            if xs:
                opt[e] = xs
        if not opt:
            return
        opts[i, j] = opt
    for star in duals(cols):
        if any(((j == star[i]) not in opts[i, j] for i, j in pairs)):
            continue
        yield (star, {ij: o[star[ij[0]] == ij[1]] for ij, o in opts.items()})


def solve(d, b, w, star, op):
    """Join slices on triple orbits. Verify associativity and the aggregate idempotents."""
    I = range(len(d))
    R = I[1:]
    t = tuple(map(sum, zip(d, *w)))

    def orbit(a):
        return min(tuple(sorted(a)), tuple(sorted(star[i] for i in a)))

    keys = {ij: [orbit((*ij, k)) for k in I] for ij in op}
    domains = {}
    for ij, rows in op.items():
        if tuple(sorted(star[i] for i in ij)) < ij:
            continue
        v = keys[ij]
        domains[ij] = [
            dict(zip(v, x)) for x in rows if len(set(zip(v, x))) == len(set(v))
        ]
        if not domains[ij]:
            return
    tr = [Counter(orbit((j, star[j], k)) for j in R) for k in R]

    def good(H):
        """Require the correct regular trace as soon as its summands are assigned."""
        for k in R:
            s = t[k]
            for h, m in tr[k - 1].items():
                if h in H:
                    s -= m * H[h]
                elif s >= 0:
                    break
                else:
                    return False
            else:
                if s:
                    return False
        return True

    def recur(H, dom):
        if not dom:
            if not good(H):
                return
            A = [tuple(tuple(int(j == k) for k in I) for j in I)]
            for i in R:
                V = []
                for j in I:
                    if j == 0:
                        V.append(tuple(int(i == k) for k in I))
                        continue
                    V.append(tuple(H[orbit((i, j, star[k]))] for k in I))
                A.append(tuple(V))
            # For a symmetric based tensor, commute the multiplication matrices.
            for i in R:
                for j in range(1, i):
                    for k in R:
                        for l in R:
                            if sum(
                                (
                                    a * B[j][l] - c * B[i][l]
                                    for a, c, B in zip(A[i][k], A[j][k], A)
                                )
                            ):
                                return
            C = casimir(A)
            for (f, m), v in zip(b, w):
                if any(shift(C, v, f)):
                    return
                if any(
                    (
                        sum((a * dot(row, v) for a, row in zip(v, M))) != f * v[i]
                        for i, M in enumerate(A)
                    )
                ):
                    return
            yield tuple(A)
            return
        o = min(dom, key=lambda x: (len(dom[x]), 0 if star[x[0]] == x[1] else 1))
        for add in dom[o]:
            f = H | add
            if not good(f):
                continue
            d2 = {}
            for q, rs in dom.items():
                if q == o:
                    continue
                overlap = add.keys() & rs[0].keys()
                if overlap:
                    if len(overlap) == 1:
                        k = next(iter(overlap))
                        vals = add[k]
                        rs = [r for r in rs if r[k] == vals]
                    else:
                        rs = [r for r in rs if all(add[k] == r[k] for k in overlap)]
                    if not rs:
                        break
                if not rs[0].keys() <= f.keys():
                    d2[q] = rs
            else:
                yield from recur(f, d2)

    yield from recur({}, domains)


def can(d, M):
    """Canonical tensor under permutations within each invariant class."""
    I = range(len(d))
    R = I[1:]
    s0 = tuple((d[i], M[i][i][0], sum(M[i][j][j] for j in I)) for i in I)
    h = sorted(set(s0[1:]))
    g = [tuple(i for i in R if s0[i] == k) for k in h]
    return min(
        tuple(M[i][j][k] for i in p for j in p for k in p)
        for a in product(*(permutations(z) for z in g))
        for p in [(0,) + sum(a, ())]
    )


def reconstruct(rank, window):
    """Reconstruct commutative candidates using only the preceding ranks."""
    I = range(rank)
    R = I[1:]
    count = Counter()
    raw = {}
    for p in profiles(k=rank, lo=2):
        D = p[-1]
        if (rank == 6 and D % 2) or any(D % f for f in p):
            continue
        count["profiles"] += 1
        for b in splits(p):
            count["splits"] += 1
            for d, w in embeddings(D, b, rank - 1):
                count["rows"] += 1
                cols = list(zip(d, *w))
                if min(map(sum, cols)) < 0:
                    continue
                count["trace"] += 1
                if any(
                    not admissible(window, D, d, [i for i in I if v[i] == v[0] * d[i]])
                    for v in w
                ):
                    continue
                count["kernels"] += 1
                opts = [(-1, 1) if cols.count(c) == 1 else (-1, 0, 1) for c in cols[1:]]
                if not second(b, w, opts):
                    continue
                count["indicators"] += 1
                for dual, op in systems(D, b, d, w):
                    count["duals"] += 1
                    for N in solve(d, b, w, dual, op):
                        count["tensors"] += 1
                        key = can(d, N)
                        if key in raw:
                            assert raw[key][0] == D and raw[key][3] == p
                        else:
                            raw[key] = (D, d, dual, p, N)
    count["classes"] = len(raw)
    out = {}
    for key, (D, d, dual, p, N) in raw.items():
        if any(not admissible(window, D, d, a) for a in subrings(N, dual)):
            continue
        count["subrings"] += 1
        h = dict(fixed_lines(d, N))
        opts = [(0,) if dual[i] != i else (1,) if i in h else (-1, 1) for i in R]
        b, w = zip(*orbits(p, casimir(N), N, d))
        if not second(b, w, opts):
            continue
        count["fixed"] += 1
        if next(admissible_rows(D, d, b, w, h), None) is not None:
            out[key] = (D, d, dual, p, N)
    count["final"] = len(out)
    print(
        "Even commutative, rank" if rank == 6 else "Commutative, rank",
        rank,
        dict(count),
    )
    names = (
        "profiles",
        "splits",
        "rows",
        "trace",
        "kernels",
        "indicators",
        "duals",
        "tensors",
        "classes",
        "subrings",
        "fixed",
        "final",
    )
    counts = {
        2: [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1],
        3: [3, 4, 2, 2, 2, 2, 3, 2, 2, 2, 2, 2],
        4: [12, 18, 7, 7, 7, 6, 11, 9, 4, 4, 4, 4],
        5: [97, 156, 44, 38, 31, 27, 44, 31, 14, 14, 13, 9],
        6: [1568, 2256, 865, 642, 382, 328, 241, 184, 41, 41, 38, 16],
    }
    assert [count[k] for k in names] == counts[rank]
    return out


def inspect(t):
    D, d, dual, p, N = t
    sig = (
        D,
        tuple(sorted(d)),
        tuple(sorted(d[i] for i, k in enumerate(dual) if k != i)),
    )
    if D in (30, 462) or D == 168 and 12 in d or D == 60 and sig[-1] == (5, 5):
        B = tuple(i for i, x in enumerate(d) if x < max(d))
        sub = [(U, sum(d[i] ** 2 for i in U)) for U in subrings(N, dual)]
        dims = sorted(m for U, m in sub)
        m = sum(d[i] ** 2 for i in B)
        assert (B, m) in sub
        (((f, n), w),) = [r for r in orbits(p, casimir(N), N, d) if r[0][0] ** 2 >= D]
        assert n == 1 and D // f <= max(d) and all(w[i] == d[i] for i in B)
        print("Extra", sig, "subrings", dims, "index", D // f + 1, "row", w)
        assert (n, D // f, m, dims) == {
            30: (1, 5, 5, [5]),
            60: (1, 5, 10, [2, 10]),
            168: (1, 6, 24, [2, 6, 24]),
            462: (1, 21, 21, [3, 21]),
        }[D]
        return None
    return sig


def corank_one(five):
    """The new simple is fixed by every line. Count restrictions in its center."""
    tests = []
    for D, d, dual, p, N in five.values():
        b, w = zip(*orbits(p, casimir(N), N, d))
        h = dict(fixed_lines(d, N, singleton=True))
        count = sum(1 for _ in admissible_rows(D, d, b, w, h, singleton=True))
        tests.append((D, sum(i == j for i, j in enumerate(dual)), count))
        if count and D == 8:
            assert sorted(d) == [1, 1, 1, 1, 2] and dual == tuple(range(5))
        if count and D == 5:
            assert d == (1,) * 5
    print("Rank five (dimension, self-duals, simultaneous choices):", sorted(tests))
    assert sorted(tests) == [
        (5, 1, 1),
        (8, 3, 0),
        (8, 5, 6),
        (14, 5, 0),
        (20, 3, 0),
        (21, 1, 0),
        (24, 3, 0),
        (24, 5, 0),
        (60, 5, 0),
    ]


def tensor(N):
    return min(
        tuple(N[i][j][k] for i in p for j in p for k in p)
        for a in permutations(range(1, len(N)))
        for p in [(0,) + a]
    )


def main(path):
    window = {1: {1}}
    for rank in range(2, 6):
        tab = reconstruct(rank, window)
        window[rank] = {t[0] for t in tab.values()}
        for D, d, star, p, N in tab.values():
            if D in (6, 10, 12) and rank <= 4:
                assert (
                    sorted(d) == {6: [1, 1, 2], 10: [1, 1, 2, 2], 12: [1, 1, 1, 3]}[D]
                )
                assert all(
                    N[i][j][j] == 1
                    for i, x in enumerate(d)
                    if x == 1
                    for j, y in enumerate(d)
                    if y > 1
                )
                if D == 10:
                    assert star == tuple(range(4))
                    for i in range(4):
                        if d[i] == 2:
                            assert list(N[i][i]) == [int(j != i) for j in range(4)]
        if rank == 5:
            corank_one(tab)
    assert window == {
        1: {1},
        2: {2},
        3: {3, 6},
        4: {4, 10, 12},
        5: {5, 8, 14, 20, 21, 24, 60},
    }
    six = reconstruct(6, window)
    kept = {tensor(t[-1]) for t in six.values() if inspect(t) is not None}
    assert len(kept) == 12
    want = {
        "1.4",
        "1.6",
        "1.21",
        "1.30",
        "1.32",
        "2.11",
        "2.36",
        "2.71",
        "2.105",
        "3.47",
        "3.141",
        "7.572",
    }
    ids = {
        r["id"] for r in json.loads(Path(path).read_text()) if tensor(r["N"]) in kept
    }
    assert ids == want
    print("Twelve integral commutative models:", *sorted(ids))


if __name__ == "__main__":
    main(sys.argv[1])
