"""The printed C5+40 solution of Izumi's complete coefficient system.

Everything below works with integers. The field-norm argument in the
manuscript upgrades the single high-precision congruence to equality.
The two bits tracking homogeneity are essential for this step.

Run with python3 -B -E -S checks/izumi.py from the source directory.
"""

from functools import cache
from itertools import product
from math import isqrt
from pathlib import Path

if not __debug__:
    raise RuntimeError("Run without -O")

p = 541
mod = p**108
bound = 2 * 41 * 200**3 * 900**3
assert all(p % j for j in range(2, isqrt(p) + 1))
assert mod > bound**16


def lift(n, x):
    """The specified simple root modulo p determines a unique root modulo mod."""
    assert x % p and (x * x - n) % p == 0
    m = p
    while m < mod:
        m = min(m * m, mod)
        x = (x - (x * x - n) * pow(2 * x, -1, m)) % m
    assert (x * x - n) % mod == 0
    return x


def inv(n):
    return pow(n, -1, mod)


class Value:
    """A homogeneous quantity and its complex conjugate evaluated mod p^108.

    Subscripts 1 and 2 mean a factor zeta or rho, respectively,
    up to an element of E. The empty sum has class None.
    """

    __slots__ = ("a", "b", "tag")

    def __init__(self, tag, a, b=None):
        self.tag = tag
        self.a = a % mod
        self.b = self.a if b is None else b % mod

    def bar(self):
        return Value(self.tag, self.b, self.a)

    def __add__(self, y):
        if isinstance(y, int):
            if not y:
                return self
            y = Value(0, y)
        if self.tag is None:
            return y
        if y.tag is None:
            return self
        assert self.tag == y.tag
        return Value(self.tag, self.a + y.a, self.b + y.b)

    __radd__ = __add__

    def __mul__(self, y):
        if isinstance(y, int):
            return Value(self.tag, self.a * y, self.b * y)
        if self.tag is None or y.tag is None:
            return zero
        return Value(self.tag ^ y.tag, self.a * y.a, self.b * y.b)

    __rmul__ = __mul__

    def __neg__(self):
        return self * (-1)

    def __sub__(self, y):
        return self + (-y)

    def __rsub__(self, y):
        return (-self) + y

    def __truediv__(self, y):
        assert isinstance(y, int)
        return self * inv(y)

    def __pow__(self, k):
        assert k >= 0
        out = one
        for _ in range(k):
            out *= self
        return out

    def __eq__(self, y):
        if isinstance(y, int):
            y = zero if y == 0 else Value(0, y)
        a = self - y
        return not (a.a or a.b)


zero = Value(None, 0)
one = Value(0, 1)
r = Value(0, lift(5, 196))
s = Value(1, lift(3, 57))
t = Value(1, lift(10 + 2 * r.a, 45))
j = lift(-1, 52)
imag = Value(1, j, -j)
phi = (1 + r) / 2
rho = Value(2, lift(phi.a, 95))
X2 = (-120 + 60 * r + s * (3 * r - 5) * t) / 480
X = Value(0, lift(X2.a, 114))
Y = X * (s * (r + 1) * t - 4 * r - 8) * (phi - 1) / 8
H = rho * (phi - 1) ** 2 * r * s / 15
assert Y * Y == (-120 + 60 * r - s * (3 * r - 5) * t) / 480
assert H * H == (r - 2) / 15
q = (r - 1 + imag * t) / 4
xi = (1 + imag * s) / 2
zeta = (s + imag) / 2
assert zeta * zeta == xi and xi**3 == -1 and 1 + sum(q**i for i in range(1, 5)) == 0
assert sum(q ** (2 * i * i % 5) for i in range(5)) == -r
assert q * q.bar() == zeta * zeta.bar() == 1
assert q**5 == 1 and zeta**12 == 1
G = range(5)
I = range(8)
c = [xi] * 4 + [xi.bar()] * 4
charge = [(1, 0), (2, 0), (0, 1), (0, 2), (2, 2), (1, 1), (1, 2), (2, 1)]


def sign(*args):
    return -1 if sum(args) % 2 else 1


def phases(i):
    return q ** (i % 5)


def read():
    path = Path(__file__).resolve().parents[1] / "izumi40.tex"
    words = (
        path.read_text()
        .split(r"\begin{verbatim}")[1]
        .split(r"\end{verbatim}")[0]
        .split()
    )
    seeds = {}
    for w in words:
        if w in ("A", "S1", "S5"):
            assert w not in seeds
            cur = seeds[w] = []
        else:
            a, b = w.split("/")
            assert len(a) == 4 and all(int(s) in I for s in a)
            cur.append((tuple(map(int, a)), int(b)))
    assert [len(seeds[k]) for k in ("A", "S1", "S5")] == [100, 18, 18]
    return seeds


def propagate(seeds, vals, mode):
    out = {}

    def steps(key, b):
        i, j, k, l = key
        yield (k ^ 1, l ^ 1, i ^ 1, j ^ 1), sign(i, j, k, l) * c[i] * c[k].bar() * b
        yield (k, j ^ 1, i, l ^ 1), sign(j, l) * b.bar()
        if mode:
            yield (j, k ^ 1, i ^ 1, l), -sign(i, k) * (xi**mode) * c[l].bar() * b

    for key, n in seeds:
        assert key not in out and 0 < n < len(vals)
        todo = [(key, vals[n])]
        while todo:
            v, a = todo.pop()
            if v in out:
                assert out[v] == a
            else:
                out[v] = a
                todo.extend(steps(v, a))
    assert len(out) == (396 if mode else 392)
    return out


def shapes():
    h = r * s / 15  # 1 / sqrt(15)
    vals = [zero] + [
        v * zeta**l for v in (H, phi * H, h, (phi - 1) * h) for l in range(12)
    ]
    small = imag * (r - 2) * h
    vals.extend(
        [
            (5 - 3 * r) / 10,
            small,
            -small,
            (5 - 2 * r) / 10 + imag * h / 2,
            (5 - 2 * r) / 10 - imag * h / 2,
        ]
    )
    odd = [zero] + [rho**j * zeta**l for j in range(5) for l in range(12)]
    L = read()
    return (
        propagate(L["A"], vals, 0),
        propagate(L["S1"], odd, 1),
        propagate(L["S5"], odd, 5),
    )


# The charge of the missing fourth index is uniquely determined.
by_charge = {a: i for i, a in enumerate(charge)}


def sub(i, j, k):
    return by_charge.get(
        tuple((a + b - c) % 3 for a, b, c in zip(charge[i], charge[j], charge[k]))
    )


fourth = {(i, j, k): sub(i, j, k) for i, j, k in product(I, repeat=3)}
keys = [(i, j, k, l) for (i, j, k), l in fourth.items() if l is not None]
assert len(keys) == 456
assert all(all((a + b) % 3 == 0 for a, b in zip(charge[j], charge[j ^ 1])) for j in I)


def gaussian(V):
    return [sum(phases(g * a - 2 * g * g) * V[a] for a in G) * r / 5 for g in G]


def projection(V, lam):
    W = gaussian(V)
    U = gaussian(W)
    return [(V[i] + lam.bar() * W[i] + (lam.bar() ** 2) * U[i]) / 3 for i in G]


def rotate(key):
    i, j, k, l = key
    return (j, k ^ 1, i ^ 1, l), -sign(i, k) * c[l]


def tensor():
    A, P, T = shapes()
    assert set(A) | set(P) | set(T) <= set(keys)
    delta = [one, zero, zero, zero, zero]
    w = imag * phases(-1)
    alt = [zero, w, zero, zero, -w]
    even = {e: projection(delta, xi**e) for e in (1, 3, 5)}
    odd = {e: projection(alt, xi**e) for e in (1, 5)}
    assert all(v == 0 for v in projection(alt, xi**3))
    norm = {e: ((5 + 2 * r) if e == 3 else (5 - r) / 4) for e in even}
    assert all(3 * norm[e] * even[e][0] == 1 for e in even)
    B = {}
    for idx in keys:
        idx1, a = rotate(idx)
        idx2, b = rotate(idx1)
        p = A.get(idx, zero)
        u = a * A.get(idx1, zero)
        v = a * b * A.get(idx2, zero)
        W = {}
        for e in even:
            invlam = xi ** (6 - e)
            W[e] = norm[e] * (p + invlam * u + (invlam**2) * v)
        x = X * P.get(idx, zero)
        y = Y * T.get(idx, zero)
        B[idx] = tuple(
            sum(f[g] * W[e] for e, f in even.items()) + odd[1][g] * x + odd[5][g] * y
            for g in G
        )
        assert B[idx][0] == p
        assert len({v.tag for v in B[idx]}) == 1 and B[idx][0].tag is not None
    assert [sum(B[idx][g].a != 0 for idx in B) for g in G] == [392, 456, 456, 456, 456]
    assert len({v.a for vs in B.values() for v in vs}) == 598
    # Two expressions with a common nonzero residue have the same tag.
    # Their difference is subject to the same norm bound.
    assert len({(v.tag, v.a) for vs in B.values() for v in vs if v.a}) == 597
    print(
        "136 seeds, 598 values, 2216 nonzero entries, all with homogeneous expressions."
    )
    return B


def linear(B):
    missing = (zero,) * 5
    for (i, j, k, l), col in B.items():
        rot, fac = rotate((i, j, k, l))
        rhs = B[rot]
        t1 = B[k, j ^ 1, i, l ^ 1]
        t2 = B[i ^ 1, l, k ^ 1, j]
        t3 = B[k ^ 1, l ^ 1, i ^ 1, j ^ 1]
        for g, Y in enumerate(gaussian(col)):
            b = col[g]
            a = phases(2 * g * g)
            assert Y == fac * rhs[g]
            assert b.bar() == sign(j, l) * a * t1[-g]
            assert b.bar() == sign(k, i) * c[i] * c[k].bar() * a * t2[-g]
            assert b == sign(i, j, k, l) * c[k] * c[i].bar() * t3[g]
    for idx in product(I, repeat=4):
        if idx in B:
            continue
        i, j, k, l = idx
        assert all(
            y not in B
            for y in (
                (j, k ^ 1, i ^ 1, l),
                (k, j ^ 1, i, l ^ 1),
                (i ^ 1, l, k ^ 1, j),
                (k ^ 1, l ^ 1, i ^ 1, j ^ 1),
            )
        )
    invd = (9 * r - 20) / 5
    for i, j0 in product(I, repeat=2):
        target = -invd if i == j0 else zero
        assert sum(B.get((k, i, k, j0), missing)[0] for k in I) == target
        assert sum(B.get((i, k, j0, k), missing)[0] for k in I) == target
    # Both Gram matrices. Missing terms and off-block entries are zero.
    for g in G:
        for reverse in (False, True):
            rows = {}
            for (i, j, k, l), v in B.items():
                a, b = (i, k), (j, l)
                if reverse:
                    a, b = b, a
                rows.setdefault(a, {})[b] = v[g]
            assert len(rows) == 64
            for a, X in rows.items():
                for b, Y in rows.items():
                    val = sum(X[k] * Y[k].bar() for k in X.keys() & Y.keys())
                    rhs = one / 5 if a == b else zero
                    if not g and a[0] == a[1] and b[0] == b[1]:
                        rhs -= invd
                    assert val == rhs
    print("Fourier, both traces, both Gram and all conjugation identities verified.")


def cubic(B):
    # Precompute the first two factors, including all signs and c's.
    entries = {k: tuple(x.a for x in seq) for k, seq in B.items()}

    def shift(v, k):
        return v[k:] + v[:k]

    cycles = {key: [shift(seq, k) for k in G] for key, seq in entries.items()}

    @cache
    def first(A, B0):
        i = B0[0] ^ 1
        t = B0[2] ^ 1
        factor = sign(i, t) * c[i].a * c[t].b % mod
        a = tuple(w.b * factor % mod for w in B[A])
        return tuple(tuple(t * u % mod for t, u in zip(a, b)) for b in cycles[B0])

    const = (9 - 4 * r) * inv(5)  # 1 / (d sqrt5)
    qhk = [[phases(-h * k).a for k in G] for h in G]
    cases = 0
    terms = 0
    for i, u, v, w, p0 in product(I, repeat=5):
        z = by_charge.get(
            tuple(
                (a + b + e - d - f) % 3
                for a, b, e, d, f in zip(
                    charge[i], charge[v], charge[w], charge[u], charge[p0]
                )
            )
        )
        if z is None:
            continue
        cases += 1
        tags = set()
        products = []
        for a in I:
            s0 = fourth[v, w, a]
            t0 = fourth[p0, z, a]
            if s0 is None or t0 is None:
                continue
            A = (v, w, a, s0)
            U = (i ^ 1, u, t0 ^ 1, s0)
            C = (p0, z, a, t0)
            tags.add(B[A][0].tag ^ B[U][0].tag ^ B[C][0].tag)
            products.append((first(A, U), cycles[C]))
        terms += len(products) * 125
        y = fourth[v, i, p0]
        if y is not None:
            V = (p0, y, v, i)
            W = (z, w ^ 1, y, u ^ 1)
            tags.add(B[V][0].tag ^ B[W][0].tag)
            right = entries[V]
            aux = entries[W]
        constant = 0
        if i == u and w == v ^ 1 and z == p0 ^ 1:
            tags.add(0)
            constant = sign(p0 ^ 1, v) * c[u].a * const.a % mod
        assert len(tags) == 1
        for h in G:
            m = sign(u, w) * aux[h] if y is not None else 0
            for k in G:
                ans = constant
                for left, steps in products:
                    b0, b1, b2, b3, b4 = left[h]
                    a0, a1, a2, a3, a4 = steps[k]
                    ans += a0 * b0 + a1 * b1 + a2 * b2 + a3 * b3 + a4 * b4
                if m:
                    ans -= ((m * right[k]) % mod) * qhk[h][k]
                assert ans % mod == 0, (i, u, v, w, p0, z, h, k)
    assert cases == 29128
    print(
        cases * 25, "supported cubic equations,", terms, "charge-compatible summands."
    )
    print(
        "All", 25 * 8**6, "cubic identities verified, including the zeros by support."
    )


if __name__ == "__main__":
    B = tensor()
    linear(B)
    cubic(B)
