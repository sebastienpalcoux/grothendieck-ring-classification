"""Replay the rank-40 center classification in both extensions.

Run python3 -B quartic_center.py. No dependencies outside this directory.
"""

from collections import Counter
from itertools import product

from quartic_modular import (
    BRANCH,
    D,
    E,
    O,
    T,
    U,
    dot,
    eye,
    inv,
    p,
    rank_p,
    root,
    units,
    verify,
)
from quartic_twists import twists

if not __debug__:
    raise RuntimeError("Run without -O. The checks use assertions.")


def known(A, n):
    m, f = A.size, A.base.exterior
    return tuple(f(u[:m]) + f(u[m:]) for u in n)


def match(A, n, S, t):
    m, N = 2 * A.size, len(n)
    B = BRANCH[A.base.half]
    collapsed = N == 37
    labels = [i for i in range(40) if not collapsed or i not in (23, 24, 25)]
    scale = [2 if collapsed and j == 22 else 1 for j in range(40)]
    absolute = known(A, n)
    for sig, swap in product((1, -1), (False, True)):
        idx = (0, 1, 2, 4, 3, 5) if swap else range(6)
        X = [tuple(v[k] for k in idx) for v in absolute]
        opts = [
            [
                j
                for j in labels
                if t[i] == (sig * T[j]) % 48
                and X[i] == tuple(scale[j] * v for v in B[j])
            ]
            for i in range(N)
        ]
        if not all(opts):
            continue
        R = [
            [e.at(sig) * inv(48) * scale[j] % p for j, e in enumerate(row)] for row in E
        ]
        order = sorted(range(m), key=lambda i: len(opts[i]))

        def assign(u, opts=opts, R=R, order=order):
            if len(u) == m:
                a = [u[i] for i in range(m)]
                used = set(a)
                for i in range(m, N):
                    # Equal keys are interchangeable.
                    k = next(
                        (
                            j
                            for j in opts[i]
                            if j not in used
                            and all(S[l][i] == R[a[l]][j] for l in range(m))
                        ),
                        None,
                    )
                    if k is None:
                        return
                    a.append(k)
                    used.add(k)
                return tuple(a)
            i = order[len(u)]
            for j in opts[i]:
                if (
                    j not in u.values()
                    and S[i][i] == R[j][j]
                    and all(S[i][k] == R[j][l] for k, l in u.items())
                ):
                    a = assign({**u, i: j})
                    if a:
                        return a

        a = assign({})
        if a:
            return a, sig, scale


def compare(A, n, S, t):
    """With one matching at p, check all low rows in characteristic zero."""
    a, sig, scale = match(A, n, S, t)
    m, b = A.size, A.base
    for i in range(2 * m):
        k = i // 2
        row = b.A[k]
        d = b.dims[k]
        v = d + b.ext * dot(n[i][m:], b.dims)
        assert v.at() * inv(D.at()) % p == A.q[i]
        M = dot(A.P, row)
        if M != O:
            u, w = d * (D * d - 2 * v * b.b), v * b.b * M
        else:
            u = next(e for e in root[::12] if e.at() == A.w[i])
            w = U
        assert u.at() * inv(w.at()) % p == A.w[i]
        assert d * u * u == u * w * M + w * w * row[A.K]
        for j, group in enumerate(n):
            e = E[a[i]][a[j]].sigma(sig) * scale[a[j]]
            assert e * w * D * d == 48 * v * (
                w * dot(group[:m], row) + u * dot(group[m:], row)
            )
    return tuple(sorted(a[: 2 * m]))


def unipotent():
    """Verify the Galois unipotent formula on all rows of the comparison."""
    for a in units:
        b = pow(a, -1, 48)
        for i in range(40):
            v = tuple(x * root[(a * k) % 48] for x, k in zip(E[i], T))
            for j in range(40):
                u = E[i][j].sigma(b)
                assert u == E[i][j].sigma(a)
                assert dot(v, E[j]) == 48 * root[(-b * (T[i] + T[j])) % 48] * u


def difference(group):
    i, *others = group
    return tuple(tuple(int(j == i) - int(j == k) for j in range(40)) for k in others)


def annihilate(rows, constraints):
    for v in constraints:
        support = [(i, k) for i, k in enumerate(v) if k]
        for row in rows:
            assert sum((row[i] * k for i, k in support), O) == O


def check_rank(rows, n):
    assert rank_p([tuple(x.at() for x in v) for v in rows]) == n


def span(half, low, N, dual):
    if half:
        groups = ((4, 5), (10, 11), (12, 13), (14, 15), (18, 19), (20, 21))
        assert all(dual[a] == b for a, b in groups)
    else:
        groups = ((22, 23, 24, 25), (26, 27), (36, 38), (37, 39))
        assert all(v != 2 * E[0][22] for v in E[0])
        assert dual[26:28] == (26, 27)
        assert all(dual[i] != i for g in groups for i in g if i not in (26, 27))
    constraints = sum((difference(g) for g in groups), ())
    assert len(constraints) == 6
    rest = [(i,) for i in range(40) if all(i not in g for g in groups)]
    partition = [*groups, *rest]
    # Check stability of the vectors constant on these sets.
    for g in partition:
        assert len({T[i] for i in g}) == len({BRANCH[half][i] for i in g}) == 1
        assert len(g) == 1 or set(map(dual.__getitem__, g)) == set(g)
        v = [sum(E[j][i] for j in g) for i in range(40)]
        annihilate((v,), constraints)
    source = [tuple(e * U for e in eye(40)[i]) for i in low]
    source.extend(E[dual[i]] for i in low)
    for i in low:
        for a in units:
            source.append(tuple(v * root[(a * e) % 48] for v, e in zip(E[i], T)))
    if not half:
        v = (0,) * 30 + (1, 1, -1, -1)
        extra = (v + (2, 2, 0, 0, 0, 0), v + (0, 0, 2, 2, 0, 0))
        assert rank_p((*constraints, *extra)) == 8
        annihilate(source, extra)
        check_rank(source, 32)
        for i in (18, 20):
            source.append(tuple(v * root[e] for v, e in zip(E[i], T)))
        # The fermion exchanges precisely these forced odd pairs outside
        # the two repeated odd groups. The rows detect them.
        odd = [i for i in range(40) if E[6][i] == -E[0][i]]
        forced = []
        for i in odd:
            a = [
                j
                for j in odd
                if T[i] == T[j]
                and all(E[k][j] * E[0][k] == E[k][i] * E[6][k] for k in low)
            ]
            if len(a) == 1 and a[0] > i:
                forced.append((i, a[0]))
        assert forced == [(12, 13), (14, 15), (16, 17), (18, 19)]
        assert odd == list(range(12, 30))
        for i in odd + list(range(36, 40)):
            a = {
                j
                for j in range(40)
                if T[j] == (T[i] + 24 * (i >= 36)) % 48
                and all(E[k][j] * E[0][k] == E[k][i] * E[6][k] for k in low)
            }
            assert a == next(set(g) for g in partition if N[6][i].index(1) in g)
        for i, g in [(22, (22, 23, 24, 25)), (26, (26, 27)), (36, (36, 38))]:
            assert (i in odd) == (i < 36)
            assert {
                k
                for k in range(40)
                if T[i] == T[k] and all(E[a][i] == E[a][k] for a in low)
            } == set(g)
    annihilate(source, constraints)
    check_rank(source, 34)
    # The candidate does have the fermion required by the block argument.
    perm = tuple(v.index(1) for v in N[6])
    assert sum(i == j for i, j in enumerate(perm)) == 4
    assert {perm[i] for i in (36, 38)} == {37, 39}


def verify_counts(stats, half):
    """Check both enumeration tables, including every excluded rank."""
    expected = Counter(lifts=31 if half else 1050)
    if half:
        frames = (0, 0, 1, 0, 0, 0, 0, 0, 0, 1)
        expected["frames", (frames, 0)] = 4
        expected["orbits", 0] = 23
        expected["unphased", 0] = 24
        for size, count in [(34, 4), (37, 8), (40, 4)]:
            expected["rank", 0, size] = count
        for key, count in zip(("sts", "nu", "phase"), (1296, 1, 1)):
            expected[key, (0, 40)] = count
    else:
        frames = (0, 0, 0, 0, 0, 0, 2, 2, 3)
        for kappa, splits, orbits in [(0, 576, 89), (4, 192, 66)]:
            expected["frames", (frames, kappa)] = splits
            expected["orbits", kappa] = orbits
            expected["unphased", kappa] = 96
            for size, count in [(37, 64), (40, 448)]:
                expected["rank", kappa, size] = 8
                expected["sts", (kappa, size)] = count
                if kappa == 4:
                    expected["nu", (kappa, size)] = 16
                    expected["phase", (kappa, size)] = 4
    assert {k: v for k, v in stats.items() if k[0] != "admissible"} == dict(expected)


def main():
    N, dual = verify()
    unipotent()
    assert sum(i == j for i, j in enumerate(dual)) == 20
    for half in (True, False):
        assert [i for i, v in enumerate(BRANCH[half]) if v[0]] == [0, 1, 8, 9, 16, 17]
        assert all(v[0] <= 1 for v in BRANCH[half])
        if not half:
            pure = BRANCH[0][18:]
            assert [i for i, v in enumerate(BRANCH[0]) if not any(v[:3])] == list(
                range(18, 40)
            )
            assert all((a + b) % 2 == z % 2 == 0 for _, _, _, a, b, z in pure)
            assert sum(v[-1] ** 2 for v in pure) == 128
        stats = Counter()
        low = set()
        for A, n, S, t in twists(half, stats):
            low.add(compare(A, n, S, t))
            if not half:
                assert A.K == 4 and t[12] in (9, 15, 33, 39)
        verify_counts(stats, half)
        positions = (
            (0, 1, 2, 3, 6, 7, 8, 9, 16, 17, 22, 23, 24, 25, 26, 27, 30, 31, 32, 33)
            if half
            else tuple(range(18))
        )
        assert low == {positions}
        span(half, positions, N, dual)
        print("half-E6" if half else "Ising")
        for k, v in stats.items():
            if k[0] != "admissible":
                print(" ", k, v)
    print("Exact low rows, modular identities, indicators and ranks verified.")


if __name__ == "__main__":
    main()
