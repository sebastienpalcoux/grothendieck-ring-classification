"""Determine twists using the known rows of S. Arithmetic in F_p."""

from functools import cache
from itertools import combinations_with_replacement as multisets
from itertools import product
from math import gcd

from quartic_modular import diagmul, dot, inv, mv, p, reduce_p, rt, solve, transpose
from quartic_relative import dual, tables


def moment(S, low, rays):
    """Use STS on pairs of low indices to solve for the sums over rays."""
    # rays is a tuple of (column index, gcd) for each primitive ray.
    cols = tuple(diagmul(inv(g), transpose(S)[j]) for j, g in rays)
    n = len(low)
    u = [rt[e] for e in low]
    left, right = [], []
    for i in range(n):
        row = tuple(t * s % p for s, t in zip(S[i], u))
        for j in range(i, n):
            b = rt[(-low[i] - low[j]) % 48] * S[i][j] - dot(row, S[j][:n])
            left.append(tuple(c[i] * c[j] % p for c in cols))
            right.append(b % p)
    return solve(left, right)


@cache
def packets(n, order, total):
    """Multisets of n exponents with a given sum of roots."""
    if not n:
        return ((),) if not total else ()
    allowed = (9, 15, 33, 39) if order == 16 else tuple(range(0, 48, 2))
    # The first n-1 determine the last.
    ix = {rt[k]: k for k in allowed}
    out = []
    for v in multisets(allowed, n - 1):
        k = ix.get((total - sum(rt[j] for j in v)) % p)
        if k is not None and (not v or v[-1] <= k):
            out.append((*v, k))
    return tuple(out)


def packets_on_ray(groups, total):
    # Only one ray ever has nonprimitive labels, one with gcd two.
    a, *b = groups
    j, g, n, order = a
    if not b:
        for v in packets(n, order, total * inv(g * g) % p):
            yield ((j, v),)
    else:
        k, h, n0, o = b[0]
        assert len(b) == 1 and (g, h, n0, o) == (1, 2, 1, 24)
        for e in range(0, 48, 2):
            for v in packets(n, order, (total - 4 * rt[e]) % p):
                yield ((j, v), (k, (e,)))


def groups(A, n, S, even):
    m = A.size
    occ = dict()
    for j in range(2 * m, len(n)):
        occ.setdefault(n[j], []).append(j)
    rays, free = {}, []
    for v, labels in occ.items():
        i = labels[0]
        if not A.base.half and even[i]:
            free.append(i)
            continue
        g = gcd(*v)
        u = tuple(a // g for a in v)
        rays.setdefault(u, []).append((i, g, len(labels), A.base.order_bound(v[m:])))
    reps = [u[0] for u in occ.values()]
    rows = {j: occ[n[j]] for j in reps}
    f = A.base.N[A.row_indices(n)[1] // 2]
    action = {j: n.index((0,) * m + mv(f, n[j][m:])) for j in reps}
    forced = []
    if free:
        a, b, c = free = sorted(free, key=lambda j: len(rows[j]))
        assert [len(rows[j]) for j in free] == [2, 2, 6]
        assert all(action[j] == j for j in free)
        # sigma_13 exchanges a and b. It fixes every pure Ising twist
        # under the square action. Uses distinct columns up to sign.
        v = reduce_p(mv(A.conjugate(n[: 2 * m], 13), n[a][m:]))
        assert [j for j in reps if transpose(S)[j] in (v, diagmul(-1, v))] == [b]
    for j in reps:
        if j not in free:
            forced.append((j, action[j], 24 if even[j] else 0))
    return (
        tuple(tuple(sorted(u, key=lambda g: g[1])) for u in rays.values()),
        free,
        rows,
        forced,
    )


def sts(S, low, rays, forced, rows):
    target = moment(S, low, [(r[0][0], r[0][1]) for r in rays])
    if target is None:
        return
    options = [tuple(packets_on_ray(ray, u)) for ray, u in zip(rays, target)]
    for parts in product(*options):
        t = dict(sum(parts, ()))
        if all(t[j] == tuple(sorted((a + b) % 48 for a in t[i])) for i, j, b in forced):
            trial = list(low) + [None] * (len(S[0]) - len(low))
            for i, v in t.items():
                for j, e in zip(rows[i], v):
                    trial[j] = e
            yield trial


@cache
def even_options():
    candidates = range(0, 24, 2)
    out = []
    for a in candidates:
        for triple in multisets(candidates, 3):
            out.append(tuple(e for x in (a, a, *triple) for e in (x, x + 24)))
    return tuple(out)


def indicator_coefficients(A, n, S, tau):
    m = A.size
    q = S[A.row_indices(n)[0]]
    weights = tuple(d * rt[-2 * e % 48] % p for d, e in zip(A.base.d, tau))
    N = A.base.products(weights)
    for k in (0, 2):
        v = (0,) * m + A.base.eye[k]
        ok = (1, p - 1) if dual(A, v) == v else (0,)
        a = tuple(row[k] for row in N)
        coeff = tuple(
            q[j] * dot(a, u[m:]) * inv(A.base.d0) % p for j, u in enumerate(n)
        )
        yield coeff, ok


@cache
def contribution(t, coeff):
    return sum(rt[2 * a % 48] * x for a, x in zip(t, coeff)) % p


@cache
def even_filter(coeff, ok):
    return tuple(t for t in even_options() if contribution(t, coeff) in ok)


def filtered(known, tests, free):
    if not free:
        if all(contribution(tuple(known), c) in ok for c, ok in tests):
            yield tuple(known)
        return
    t = tuple(e if e is not None else 0 for e in known)
    opts = None
    for coeffs, ok in tests:
        const = tuple(c if j not in free else 0 for j, c in enumerate(coeffs))
        left = contribution(t, const)
        wanted = tuple((v - left) % p for v in ok)
        var = tuple(coeffs[j] for j in free)
        if opts is None:
            opts = even_filter(var, wanted)
        else:
            opts = [v for v in opts if contribution(v, var) in wanted]
        if not opts:
            return
    for v in opts:
        for j, e in zip(free, v):
            known[j] = e
        yield tuple(known)


def commute(A, n, S, t):
    """The off-block entries of S T^16 S^-1 must vanish."""
    assert len(set(n[: len(S)])) == len(S)
    phases = [rt[16 * (e % 3)] for e in t]
    for i, row in enumerate(S):
        u = tuple(a * b % p for a, b in zip(row, phases))
        for j in range(len(S)):
            if (t[i] - t[j]) % 16:
                if dot(u, S[n.index(dual(A, n[j]))]) % p:
                    return False
    return True


def twists(half, stats):
    for A, n, S, even in tables(half, stats):
        tag = A.K, len(n)
        rays, free, rows, forced = groups(A, n, S, even)
        assert len(rays) == (7 if half else 6)
        extra = tuple(i for k in free for i in rows[k])
        for tau in A.base.low_twists():
            low = tuple(e for e in tau for _ in range(2))
            tests = tuple(indicator_coefficients(A, n, S, tau))
            for u in sts(S, low, rays, forced, rows):
                stats["sts", tag] += 1
                for t in filtered(u, tests, extra):
                    stats["nu", tag] += 1
                    if commute(A, n, S, t):
                        stats["phase", tag] += 1
                        yield A, n, S, t
