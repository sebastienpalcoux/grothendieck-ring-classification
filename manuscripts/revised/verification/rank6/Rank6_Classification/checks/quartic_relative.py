"""Two regular bimodule extensions. Determine their relative fusion
rules and the low columns, then enumerate the pure columns by orbits.
"""

from functools import cache
from itertools import product
from math import isqrt

from quartic_modular import (
    D,
    O,
    U,
    add,
    diagmul,
    dot,
    eye,
    fusion,
    h,
    inv,
    lin,
    mm,
    mv,
    p,
    r,
    rank_p,
    reduce_p,
    root,
    rt,
    sub,
    transpose,
    x,
    y,
)


def base(half):
    if half:
        # HRW order: 1, f, X1,...,X5,U,V,W
        t = U + h
        code = (O, U, t, t + 1, t + 2, 2 * t, root[12] * (t + 2))
        rows = (
            (1, 1, 2, 2, 2, 2, 2, 3, 3, 4),
            (1, 1, -2, -2, -2, 2, 2, 3, 3, -4),
            (2, -2, 0, 0, 0, 5, -5, -2, 2, 0),
            (2, -2, 0, -6, 6, -2, 2, -2, 2, 0),
            (2, -2, 0, 6, -6, -2, 2, -2, 2, 0),
            (2, 2, 5, -2, -2, 2, 2, -2, -2, 0),
            (2, 2, -5, 2, 2, 2, 2, -2, -2, 0),
            (3, 3, -2, -2, -2, -2, -2, 1, 1, 4),
            (3, 3, 2, 2, 2, -2, -2, 1, 1, -4),
            (4, -4, 0, 0, 0, 0, 0, 4, -4, 0),
        )
        A = tuple(tuple(code[i] if i >= 0 else -code[-i] for i in row) for row in rows)
        forget = transpose(
            (
                (1, 0, 0, 0, 0, 0, 0, 1, 0, 1),
                (0, 1, 0, 0, 0, 0, 0, 0, 1, 1),
                (0, 0, 1, 1, 1, 1, 1, 1, 1, 1),
            )
        )
        return A, 6 * U + 2 * h, forget, y, (1, 1, 2)

    I = ((U, U, r), (U, U, -r), (r, -r, O))
    A = tuple(
        tuple(I[a][c] * I[b][d] for c, d in product(range(3), repeat=2))
        for a, b in product(range(3), repeat=2)
    )
    e, g, s = eye(3)
    return A, 4 * U, (e, g, s, g, e, s, s, s, (1, 1, 0)), x, (3, 3, 4)


def lifts(target, vectors):
    if not vectors:
        if not any(target):
            yield ()
        return
    v = vectors[0]
    bound = min(b // a for a, b in zip(v, target) if a)
    for j in range(bound + 1):
        for tail in lifts(target, vectors[1:]):
            yield (j, *tail)
        target = sub(target, v)


@cache
def square_root(b):
    """Tonelli-Shanks. Return one root modulo p, or None."""
    assert b % p
    if pow(b, (p - 1) // 2, p) != 1:
        return None
    j = next(i for i in range(2, p) if pow(i, (p - 1) // 2, p) == p - 1)
    # p-1 = 3 * 2^18
    n, u, v, a = 18, pow(j, 3, p), pow(b, 3, p), pow(b, 2, p)
    while v != 1:
        i = next(i for i in range(1, n) if pow(v, 1 << i, p) == 1)
        t = pow(u, 1 << (n - i - 1), p)
        n, u, v, a = i, t * t % p, v * t * t % p, a * t % p
    assert a * a % p == b
    return a


class Relative:
    def __init__(self, half):
        self.half = half
        self.A, self.b, self.forget, self.ext, self.target = base(half)
        self.size = len(self.A)
        self.N, self.star = fusion(self.A, self.b)
        self.eye = eye(self.size)
        self.dims = self.A[0]
        self.d0 = self.b.at()
        self.X = self.ext.at()
        self.D = D.at()
        self.d = tuple(a.at() for a in self.dims)
        self.chi = self.characters(1)

    def characters(self, k):
        return tuple(
            diagmul(inv(t.at(k)), tuple(e.at(k) for e in row))
            for row, t in zip(self.A, self.dims)
        )

    def low_twists(self):
        if self.half:
            yield (0, 24, 36, 20, 20, 8, 32, 0, 24, 0)
        else:
            for ell in range(1, 16, 2):
                t = (0, 24, 3 * ell)
                yield tuple((a - b) % 48 for a in t for b in t)

    def products(self, P):
        return tuple(lin(P, rows) for rows in zip(*self.N))

    def exterior(self, m):
        return lin(m, self.forget)

    def order_bound(self, m):
        # H pure columns have q2=0 or q6=q3=q0=0.
        if not self.half:
            return 24
        a, b, c = self.exterior(m)
        if c == a + b:
            return 24
        return 16 if c == 2 * (a + b) else 0

    def roots(self, P, K):
        roots, weights = [], []
        for k, row in enumerate(self.chi):
            z, sign = dot(row, P) % p, row[K]
            assert sign in (1, p - 1)
            if sign == p - 1:
                assert z == 0
                a = rt[12]
            else:
                m = square_root((z * z + 4) % p)
                if m is None:
                    return
                a = (z + m) * inv(2) % p
            for w in (a, (z - a) % p):
                assert (w * w - z * w - sign) % p == 0
                roots.append(w)
                weights.append(self.d[k] * inv(self.d0 * (1 + sign * w * w)) % p)
        return roots, weights

    def tables(self, stats):
        # Exchange of the two Ising factors is allowed.
        for P in lifts(self.target, self.forget):
            stats["lifts"] += 1
            if not self.half and P > tuple(
                P[3 * j + i] for i, j in product(range(3), repeat=2)
            ):
                continue
            if P != tuple(P[k] for k in self.star):
                continue
            for K in (0,) if self.half else (0, 4):
                if mv(self.N[K], P) != P:
                    continue
                data = self.roots(P, K)
                if data is not None:
                    A = Rules(self, P, K, *data)
                    yield from A.low_frames(stats)


class Rules:
    def __init__(self, base, P, K, roots, weights):
        self.base = base
        self.P, self.K = P, K
        self.NP = base.products(P)
        self.w, self.q = roots, weights
        self.size = base.size
        self.C = []
        for i, (q, w) in enumerate(zip(weights, roots)):
            a = base.chi[i // 2]
            self.C.append(diagmul(q, a + diagmul(w, a)))

    def options(self, k):
        row = self.NP[k]
        b = self.base
        q = self.q[2 * k : 2 * k + 2]
        if not b.half and k in (2, 5, 6, 7) and any((8 * a - r.at()) % p for a in q):
            return
        # Bound the possible ordinary forgetful dimensions first.
        d = (1, 1, (1 + h.at()) % p if b.half else r.at())
        wanted = tuple((b.D * t - b.d[k]) * inv(b.X) % p for t in q)
        image = b.exterior(row)
        poss = {
            u
            for u in product(*(range(x + 1) for x in image))
            if dot(u, d) % p == wanted[0] and dot(sub(image, u), d) % p == wanted[1]
        }
        if not poss:
            return
        for v in product(*(range(entry + 1) for entry in row)):
            if b.exterior(v) not in poss:
                continue
            pair = (b.eye[k] + v, b.eye[k] + sub(row, v))
            vals = tuple(reduce_p(mv(self.C, m)) for m in pair)
            if vals[0][2 * k + 1] == vals[1][2 * k]:
                yield pair, vals

    def low_frames(self, stats):
        opts = []
        for i in range(self.size):
            a = tuple(self.options(i))
            if not a:
                return
            opts.append(a)
        key = (self.P, self.K)
        stats["admissible", key] += 1
        order = sorted(range(self.size), key=lambda i: len(opts[i]))
        links = {}
        for j, b in enumerate(order):
            for a in order[:j]:

                def block(vals, i):
                    return (
                        vals[0][2 * i],
                        vals[0][2 * i + 1],
                        vals[1][2 * i],
                        vals[1][2 * i + 1],
                    )

                good = set()
                for k, (_, v) in enumerate(opts[a]):
                    x, y, z, w = block(v, b)
                    for l, (_, u) in enumerate(opts[b]):
                        if block(u, a) == (x, z, y, w):
                            good.add((k, l))
                links[a, b] = good

        def extend(chosen):
            if len(chosen) == self.size:
                n = tuple(v for i in range(self.size) for v in opts[i][chosen[i]][0])
                s = tuple(reduce_p(mv(self.C, v)) for v in n)
                assert s == transpose(s)
                stats["frames", key] += 1
                yield self, n
                return
            b = order[len(chosen)]
            for l in range(len(opts[b])):
                if all((k, l) in links[a, b] for a, k in chosen.items()):
                    yield from extend({**chosen, b: l})

        yield from extend({})

    def pure_gram(self, n):
        a = transpose([m[self.size :] for m in n[::2]])
        b = transpose([m[self.size :] for m in n[1::2]])
        return tuple(
            tuple(2 * (i == j) + dot(v, b[j]) + dot(a[j], w) for j in range(self.size))
            for i, (v, w) in enumerate(zip(a, b))
        )

    def row_indices(self, n):
        zero = (0,) * self.size
        f = 1 if self.base.half else 3
        return n.index(self.base.eye[0] + zero), n.index(self.base.eye[f] + zero)

    def conjugate(self, n, h):
        """The q*w*chi part of the rows after the field automorphism h."""
        b = self.base
        D0, Df, u = b.b.at(h), D.at(h), b.ext.at(h)
        C = b.characters(h)
        dim = tuple(s.at(h) for s in b.dims)
        part = []
        for i, m in enumerate(n):
            k = i // 2
            chi = C[k]
            q = (dim[k] + u * dot(m[self.size :], dim)) * inv(Df) % p
            a = dot(self.P, chi) % p
            if a:
                v = q * D0 * inv(dim[k]) % p
                w = (1 - 2 * v) * inv(v * a) % p
            else:
                w = pow(self.w[i], h, p)
            assert (w * w - a * w - chi[self.K]) % p == 0
            if h == 1:
                assert (w, q) == (self.w[i], self.q[i])
            part.append(diagmul(w * q, chi))
        return tuple(part)

    def orbits(self, n, bound):
        """Necessary orbit sums. A common bound works for all frames of
        a given relative ring as the row coefficients depend only on it.
        """
        coefficients = [self.conjugate(n, h) for h in (1, 13, 17, 47)]
        vac, ferm = self.row_indices(n)
        f = self.base.N[ferm // 2]
        vectors, signs = {}, {}
        for m in possible(bound):
            if not self.base.order_bound(m):
                continue
            v = reduce_p(mv(coefficients[0], m))
            sign = v[ferm] * inv(v[vac]) % p
            if sign in (1, p - 1):
                assert v not in vectors and diagmul(-1, v) not in vectors
                vectors[v] = m
                signs[m] = sign

        good = {}
        for m in signs:
            maps = []
            for C in coefficients[1:]:
                v = reduce_p(mv(C, m))
                maps.append(vectors.get(v, vectors.get(diagmul(-1, v))))
            good[m] = (*maps, mv(f, m))
        output = []
        done = set()
        for m in signs:
            if m in done:
                continue
            todo, group = [m], {m}
            while todo:
                v = todo.pop()
                if v not in good:
                    break
                for u in good[v]:
                    if u not in group:
                        group.add(u)
                        todo.append(u)
            else:
                done.update(group)
                # A stabilizing fermion with trivial monodromy negates
                # the twist and hence forces even multiplicity.
                k = 2 if any(good[u][-1] == u and signs[u] == 1 for u in group) else 1
                rows = tuple(sorted(group)) * k
                gram = mm(transpose(rows), rows)
                if all(a <= b for x, y in zip(gram, bound) for a, b in zip(x, y)):
                    output.append((rows, gram))
        return output


def possible(M):
    """Nonnegative m with 0 < m m^t <= M entrywise."""

    def extend(v):
        k = len(v)
        if k == len(M):
            if any(v):
                yield v
            return
        b = isqrt(M[k][k])
        for j, a in enumerate(v):
            if a:
                b = min(b, M[k][j] // a)
        for a in range(b + 1):
            yield from extend((*v, a))

    yield from extend(())


def factorizations(orbits, target):
    """Split a symmetric target into (Gram, vector list) orbit sums."""
    n = len(target)
    # Treat disconnected blocks independently.
    todo = set(range(n))
    parts = []
    while todo:
        part = {min(todo)}
        while True:
            more = {i for i in todo if any(target[i][j] for j in part)}
            if more <= part:
                break
            part |= more
        todo -= part
        cells = tuple((i, j) for i in sorted(part) for j in sorted(part) if i <= j)
        target_vec = tuple(target[i][j] for i, j in cells)
        # Every admissible orbit occurs entirely within one component.
        # An orbit can contribute only if its Gram is dominated by target.
        active = [
            (a, M)
            for a, M in orbits
            if any(M[j][j] for j in part)
            and all(i <= j for x, y in zip(M, target) for i, j in zip(x, y))
        ]
        assert all(
            not x[j] for a, M in active for x in a for j in range(n) if j not in part
        )
        sums = tuple((a, tuple(M[i][j] for i, j in cells)) for a, M in active)
        choice = split(tuple(v for a, v in sums), target_vec)
        if not choice:
            return
        parts.append(tuple(tuple(m for j in opt for m in sums[j][0]) for opt in choice))
    for rows in product(*parts):
        yield sum(rows, ())


@cache
def split(G, g):
    if not any(g):
        return ((),)
    eligible = [i for i, v in enumerate(G) if all(a <= b for a, b in zip(v, g))]
    pivot = min(
        (j for j, a in enumerate(g) if a),
        key=lambda j: sum(bool(G[i][j]) for i in eligible),
    )
    out = set()
    for i in eligible:
        if G[i][pivot]:
            for subsolution in split(G, sub(g, G[i])):
                out.add(tuple(sorted((*subsolution, i))))
    return tuple(sorted(out))


def pair_product(A, u, v):
    m, N = A.size, A.base.N

    def times(x, y):
        return lin(x, tuple(lin(y, row) for row in N))

    a, b = u[:m], u[m:]
    c, d = v[:m], v[m:]
    bd = times(b, d)
    s = add(times(a, c), lin(bd, N[A.K]))
    t = add(add(times(a, d), times(b, c)), lin(bd, A.NP))
    return s + t


def dual(A, u):
    m = A.size
    return tuple(u[i] for i in A.base.star) + lin(
        tuple(u[m + i] for i in A.base.star), A.base.N[A.K]
    )


def bounds(A, n):
    d = [dual(A, v) for v in n]
    return tuple(
        tuple(
            tuple(dot(d[k], u) for k in range(j, len(n)))
            for j in range(i, len(n))
            for u in [pair_product(A, n[i], n[j])]
        )
        for i in range(len(n))
    )


def verlinde(S, vac, upper):
    inverse = tuple(map(inv, S[vac]))
    for i, row in enumerate(S):
        scaled = tuple(a * b % p for a, b in zip(row, inverse))
        for j in range(i, len(S)):
            prod = tuple(a * b % p for a, b in zip(scaled, S[j]))
            for k in range(j, len(S)):
                if dot(prod, S[k]) % p > upper[i][j - i][k - j]:
                    return False
    return True


def tables(half, stats):
    B = Relative(half)
    m = B.size
    groups = {}
    for A, n in B.tables(stats):
        groups.setdefault(A, {}).setdefault(A.pure_gram(n), []).append(n)
    for A, g in groups.items():
        K = A.K
        bound = tuple(
            tuple(max(t[i][j] for t in g) for j in range(m)) for i in range(m)
        )
        n0 = next(iter(g.values()))[0]
        vac, ferm = A.row_indices(n0)
        for choices in g.values():
            for n in choices:
                assert A.row_indices(n) == (vac, ferm)
                simple = [
                    i
                    for i, v in enumerate(n)
                    if not any(v[m:]) and i // 2 in ((0, 1) if half else (0, 1, 3, 4))
                ]
                assert simple == [vac, ferm]
        # One restriction frame suffices for Galois coefficients. Check
        # this in every embedding used to build the orbits and rule out
        # accidental vanishing of the eigenvalues after reduction.
        for alg in (1, 13, 17, 47):
            coeff = A.conjugate(n0, alg)
            assert rank_p(coeff) == m  # Injective even modulo overall sign.
            assert all(
                A.conjugate(n, alg) == coeff for frames in g.values() for n in frames
            )
            assert all(
                (dot(A.P, row).at(alg) == 0) == (dot(A.P, row) == O) for row in A.base.A
            )
        orbits = A.orbits(n0, bound)
        stats["orbits", K] += len(orbits)
        for gram, frames in g.items():
            solutions = tuple(factorizations(orbits, gram))
            if not solutions:
                continue
            for n in frames:
                upper = bounds(A, n)
                for sol in solutions:
                    assert mm(transpose(sol), sol) == gram
                    stats["unphased", K] += 1
                    N = n + tuple((0,) * m + v for v in sol)
                    S = transpose(tuple(reduce_p(mv(A.C, v)) for v in N))
                    if not verlinde(S, vac, upper):
                        continue
                    even = tuple(a == b for a, b in zip(S[vac], S[ferm]))
                    stats["rank", K, len(N)] += 1
                    assert all(
                        (a - b) * (a + b) % p == 0 for a, b in zip(S[vac], S[ferm])
                    )
                    assert sum(even) == 22
                    assert all(S[vac])
                    yield A, N, S, even
