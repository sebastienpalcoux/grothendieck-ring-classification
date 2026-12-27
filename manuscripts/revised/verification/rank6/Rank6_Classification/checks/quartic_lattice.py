"""Positive classification. Reconstruct orthonormal bases in trace lattices."""

from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import isqrt, lcm, prod

from quartic_fields import ONE, Field, minus, square_root, squarefree
from quartic_spectra import Pair, fourier_num


def complementary_fields(D, pair):
    if isinstance(pair, Pair):
        yield pair
        return
    a, b = pair
    size, rem = divmod(D.n * a * b, D.K.disc)
    if rem:
        return
    if square_root(size):
        yield pair
    if a == b:
        for d in range(-b, b + 1):
            if -2 <= d <= 4 or (2 * b) % d or size % abs(d):
                continue
            if d % 4 == 1:
                if not squarefree(abs(d)):
                    continue
            elif d % 4 or d // 4 % 4 not in (2, 3) or not squarefree(abs(d) // 4):
                continue
            if not square_root(size // abs(d)):
                continue
            if d < 0 and (b % abs(d) or not square_root(b // abs(d))):
                continue
            yield Pair(d, 2 * b, b * b, 2)


def hnf(rows):
    """Row Hermite form via Euclidean division in successive columns."""
    A = [list(r) for r in rows]
    k = 0
    for i in range(len(A[0])):
        while True:
            candidates = [(abs(r[i]), j) for j, r in enumerate(A) if j >= k and r[i]]
            if not candidates:
                break
            _, j = min(candidates)
            A[k], A[j] = A[j], A[k]
            if A[k][i] < 0:
                A[k] = [-x for x in A[k]]
            for j, r in enumerate(A):
                if j != k and r[i]:
                    q = r[i] // A[k][i]
                    if q:
                        A[j] = [x - q * y for x, y in zip(r, A[k])]
            if all(not r[i] for r in A[k + 1 :]):
                k += 1
                break
        if k == len(A):
            break
    assert all(not any(r) for r in A[k:])
    return [tuple(r) for r in A[:k]]


@lru_cache(None)
def integral_basis(conductors):
    K = Field(conductors)
    rows = [
        v
        for v in product(range(0, 16, 4), *(range(16) for _ in range(3)))
        if K.integral(v)
    ]
    assert len(rows) ** 2 * K.disc == 4**4 * prod(K.diagonal)
    return hnf(rows + [tuple(16 * int(i == j) for j in range(4)) for i in range(4)])


def trace_lattice(D, fs):
    K = D.K
    if isinstance(fs, Pair):
        d, L, M, x = fs
        e = d % 2
        t = (d - e) // 4
        r = square_root((L * L - 4 * M) // d)
        z = square_root((x * x - 4) // d)
        assert r * r * d == L * L - 4 * M and z * z * d == x * x - 4
        keep = (0, K.ds.index(d) + 1) if x != 2 else range(4)
        extra = [(1, 0) if i in keep else ((x - z * e) // 2, z) for i in range(4)]

        # Coordinates in the basis 1,(e+sqrt(d))/2 of the quadratic order.
        def mul2(u, v):
            a, b = u
            c, f = v
            return a * c + t * b * f, a * f + b * c + e * b * f

        def trace2(u):
            return Q(2 * L * u[0] + (e * L - d * r) * u[1], 2 * M)
    else:
        d, h = fs
        extra = [(1, 1)] * 4

        def mul2(u, v):
            return u[0] * v[0], u[1] * v[1]

        def trace2(u):
            return Q(u[0], d) + Q(u[1], h)

    def mul(u, v):
        return (*K.mul(u[:4], v[:4]), *mul2(u[4:], v[4:]))

    def trace(v):
        return D.trace(v[:4]) + trace2(v[4:])

    def star(v):
        if d >= 0:
            return v
        return (*v[:4], v[4] + e * v[5], -v[5])

    def form(u, v):
        return trace(mul(u, star(v)))

    # Integral span of all monomials in the Galois units.
    units = [(*w, *z) for w, z in zip(D.units, extra)]
    A = hnf(units)
    while True:
        C = hnf(A + [mul(x, y) for x in A for y in units[1:]])
        if A == C:
            break
        A = C
    if any(form(x, y).denominator > 1 for x in A for y in A):
        return None

    # Intersect the maximal order with the trace dual of this span.
    B = [(*v, 0, 0) for v in integral_basis(K.ds)]
    B += [tuple(int(i == j) for i in range(6)) for j in range(4, 6)]
    for a in A:
        row = [form(a, b) for b in B]
        m = lcm(*(t.denominator for t in row))
        if m > 1:
            lifted = [(int(x * m) % m, *b) for x, b in zip(row, B)]
            H = hnf(lifted + [(m, 0, 0, 0, 0, 0, 0)])
            B = [r[1:] for r in H[1:]]
            assert len(B) == 6
    # Orthogonal complement of the unit. This time impose exact equality.
    assert all(trace(v).denominator == 1 for v in B)
    H = hnf([(int(trace(v)), *v) for v in B])
    assert H[0][0] == 1 and len(H) == 6
    return [v[1:] for v in H[1:]], form, mul, star


def gram_schmidt(G):
    """Diagonal squared lengths and the usual coefficients below them."""
    n = len(G)
    R = [[Q(0)] * n for _ in range(n)]
    for i in range(n):
        for j in range(i + 1):
            q = G[i][j] - sum(R[i][k] * R[j][k] * R[k][k] for k in range(j))
            R[i][j] = q if i == j else q / R[j][j]
        assert R[i][i] > 0
    return R


def reduce_basis(B, form):
    # Only integral transvections and exchanges are used.
    n = len(B)
    G = [[form(x, y) for y in B] for x in B]
    k = 1
    while k < n:
        R = gram_schmidt(G)
        for j in range(k - 1, -1, -1):
            q = round(R[k][j])
            if q:
                B[k] = tuple(x - q * y for x, y in zip(B[k], B[j]))
                for i in range(n):
                    G[k][i] -= q * G[j][i]
                for i in range(n):
                    G[i][k] -= q * G[i][j]
                for i in range(j):
                    R[k][i] -= q * R[j][i]
                R[k][j] -= q
        if R[k][k] < (Q(3, 4) - R[k][k - 1] ** 2) * R[k - 1][k - 1]:
            B[k], B[k - 1] = B[k - 1], B[k]
            G[k], G[k - 1] = G[k - 1], G[k]
            for row in G:
                row[k], row[k - 1] = row[k - 1], row[k]
            k = max(1, k - 1)
        else:
            k += 1
    assert G == [[form(x, y) for y in B] for x in B]
    return gram_schmidt(G)


def sphere(B, form):
    n = len(B)
    R = reduce_basis(B, form)
    x = [0] * n

    def recurse(i, remaining):
        if i < 0:
            if remaining == 0:
                v = tuple(sum(a * b for a, b in zip(x, row)) for row in zip(*B))
                assert form(v, v) == 1
                yield v
            return
        c = sum((R[j][i] * x[j] for j in range(i + 1, n)), Q(0))
        r = isqrt(int(remaining / R[i][i])) + 1
        lo = -c // 1
        for z in range(lo - r, lo + r + 1):
            x[i] = z
            rest = remaining - R[i][i] * (z + c) ** 2
            if rest >= 0:
                yield from recurse(i - 1, rest)

    yield from recurse(n - 1, Q(1))


def frames(vectors, form, remaining=5):
    if not remaining:
        yield ()
        return
    for i, x in enumerate(vectors):
        if len(vectors) - i < remaining:
            break
        orthogonal = [y for y in vectors[i + 1 :] if form(x, y) == 0]
        for tail in frames(orthogonal, form, remaining - 1):
            yield (x, *tail)


def second(D, pair, basis, star, H2):
    """Try all second indicator signs. A complementary pair contributes
    4 times the squared difference of its values, divided by degree 4,
    at each of its two coordinates. Its weight in the cost is therefore 2.
    """
    K = D.K
    unit = (*ONE, 1, 0 if isinstance(pair, Pair) else 1)
    s = D.s
    masses = (
        sum(Q(1, f * f) for f in pair)
        if not isinstance(pair, Pair)
        else (1 - s) ** 2 / 2
    )
    L = s * s + 4 * masses
    for signs in product(*((1, -1) if star(x) == x else (0,) for x in basis)):
        z = tuple(
            a + sum(c * b for c, b in zip(signs, v)) for a, v in zip(unit, zip(*basis))
        )
        y = D.trace(z[:4])
        if s + y < max(Q(5, 3) - s, 3 * s - 1, 3 * L - 1) or y > 1:
            continue
        if y == 1:
            if isinstance(pair, Pair):
                d, T, M, _ = pair
                u = square_root((T * T - 4 * M) // d)
                if 2 * T * z[4] + ((d % 2) * T - d * u) * z[5]:
                    continue
            elif z[4] or z[5]:
                continue
        for l, m in ((0, 1), (2, 1), (2, -1), (4, 1), (4, -1), (1, 1), (1, -1)):
            a = tuple(l * x + m * y for x, y in zip(unit, z))
            adj = K.mul(a[:4], D.adj)
            cost = [Q(b, 32 * D.n * D.n) for b in fourier_num(K, adj)]
            if isinstance(pair, Pair) and pair.disc > 0:
                d, T, M, _ = pair
                # Only the quadratic axes index quadratic subfields.
                if d not in (K.ds[j - 1] for j in K.axes):
                    if a[5]:
                        break
                else:
                    u = square_root((T * T - 4 * M) // d)
                    cost[K.ds.index(d)] += Q(
                        d * (a[5] * T - (2 * a[4] + (d % 2) * a[5]) * u) ** 2, 2 * M * M
                    )
            if any(v > H2(K.ds, j, l, m) for j, v in enumerate(cost)):
                break
        else:
            return True
    return False


def positive_tables(D, pair, counts, H2):
    if any(d * x > 1 for d, x in zip(D.K.ds, D.energy(pair))):
        return
    for fs in complementary_fields(D, pair):
        counts["algebras"] += 1
        lattice = trace_lattice(D, fs)
        if lattice is None:
            continue
        B, form, mul, star = lattice
        cols = [v for v in sphere(B, form) if D.K.sign(minus(v[:4], ONE)) >= 0]
        for basis in frames(cols, form):
            if any(star(v) not in basis for v in basis):
                continue
            counts["frames"] += 1
            X = ((*ONE, 1, 0 if isinstance(fs, Pair) else 1), *basis)
            N = [[[form(w, z) for z in X] for w in (mul(x, y) for y in X)] for x in X]
            if not all(
                a.denominator == 1 and a >= 0 for row in N for v in row for a in v
            ):
                continue
            counts["tables"] += 1
            if second(D, fs, basis, star, H2):
                counts["survivors"] += 1
                yield fs, X, [[[int(a) for a in v] for v in row] for row in N]
