"""Checks for the five charges and the trivalent multiplicities.

Run next to near40.py with Python 3.10 or later.  Scalar models and their
qubit projections are checked over Q(z_30, u), of degree 16. Only lower
bounds on ranks are needed in the reversal and multiplicity tests.
These are certified modulo 1801.
"""

from dataclasses import dataclass
from functools import cache
from itertools import combinations_with_replacement, product
from math import isqrt

from near40 import ONE, ZERO, K, check, diag, eye, mat, mm, moments, root, sqrt5, tr

if not __debug__:
    raise RuntimeError("Run without -O. The checks use assertions.")


G = range(5)
q, omega = root(6), root(10)
phi = (1 + sqrt5) / 2


def traces(kappa):
    x = (-sqrt5 * kappa * (phi - 1 + kappa) - 1 + q**-2) / (q**2 - q**-2)
    y = -1 - x
    check(x.gal(-1) == x and x * y == 3 * phi - 5)
    return x, y, (q - 1 / q) * (1 / kappa - kappa)


X, Y, Q = traces(1 / omega)
check(traces(omega) == (Y, X, -Q))


@dataclass(frozen=True)
class L:
    """a + b*u in Q(z_30)[u]/(u^2-Xu+1)."""

    a: K
    b: K = ZERO

    def __bool__(self):
        return bool(self.a or self.b)

    def __eq__(self, t):
        if isinstance(t, L):
            return self.a == t.a and self.b == t.b
        return self.a == t and self.b == 0

    def __hash__(self):
        return hash((self.a, self.b)) if self.b else hash(self.a)

    def __neg__(self):
        return L(-self.a, -self.b)

    def __add__(self, t):
        if isinstance(t, L):
            return L(self.a + t.a, self.b + t.b)
        return L(self.a + t, self.b)

    __radd__ = __add__

    def __sub__(self, t):
        return self + (-t)

    def __rsub__(self, t):
        return -self + t

    def __mul__(self, t):
        if not isinstance(t, L):
            return L(self.a * t, self.b * t)
        b = self.b * t.b
        return L(self.a * t.a - b, self.a * t.b + self.b * t.a + b * X)

    __rmul__ = __mul__

    def alt(self):
        """Interchange the two solutions at a given kappa."""
        return L(self.a + X * self.b, -self.b)

    def bar(self):
        return L(self.a.gal(-1), self.b.gal(-1)).alt()

    @cache
    def inv(self):
        other = self.alt()
        n = self * other
        check(not n.b and n.a)
        return other / n.a

    def __truediv__(self, t):
        return self * t.inv() if isinstance(t, L) else L(self.a / t, self.b / t)

    def __rtruediv__(self, t):
        return self.inv() * t


u = L(ZERO, ONE)
v = (Y + Q / (2 * u - X)) / 2
check(u + 1 / u == X and v + 1 / v == Y and (2 * u - X) * (2 * v - Y) == Q)


def scale(m, t):
    return [[v * t for v in row] for row in m]


def lin(*pairs):
    return [[sum(t * m[i][j] for m, t in pairs) for j in G] for i in G]


def adj(m):
    bar = lambda x: (
        x.bar() if isinstance(x, L) else (x.gal(-1) if isinstance(x, K) else x)
    )
    return [[bar(v) for v in col] for col in zip(*m)]


def dp(a, b):
    return sum(a[i][j] * b[j][i] for i in G for j in G)


I = eye(5)
J = diag([q**j for j in G])
W = scale(J, q**3)
U = [[ONE if (i + 1 - j) % 5 == 0 else ZERO for j in G] for i in G]
F = [[-(q ** ((2 * i * i - i * j) % 5)) / sqrt5 for j in G] for i in G]


def models():
    for exponent, r, s in ((-10, u, v), (10, v, 1 / u)):
        kappa = root(exponent)
        x, y, b = traces(kappa)
        check((r + 1 / r, s + 1 / s, (2 * r - x) * (2 * s - y)) == (x, y, b))
        h = [ONE, r, s, 1 / s, 1 / r]
        H = [[h[j] if (i + j) % 5 == 0 else ZERO for j in G] for i in G]
        T = scale(F, kappa)
        C = mat(H, adj(T))
        Ci = mat(T, H)
        check(mm(T, T, T) == I and adj(C) == Ci and mat(C, Ci) == I)
        eig = [root(e) for e in (-3, 3, 10, -10, exponent)]
        power = I
        for n in range(1, 6):
            power = mat(power, C)
            check(tr(power) == sum(t**n for t in eig))
        V = mm(C, W, Ci)
        check(mm(Ci, W, C) == mat(U, J))
        check(mat(W, V) == scale(mat(V, W), q))
        As, Hs = [], []
        for k in G:
            Hk = mat(H, diag([q ** ((-3 * k * k - k * j) % 5) for j in G]))
            Tk = mat(Ci, Hk)
            check(mm(Tk, Tk, Tk) == mat(Hk, Hk) == scale(I, q ** (-k * k)))
            As.append(mat(Tk, Ci))
            Hs.append(Hk)
        for k, A in enumerate(As):
            B = As[(k + 1) % 5]
            check(mat(B, W) == mat(W, A) and scale(mat(B, V), q**k) == A)
        print(
            "Unitary absorption model at kappa = z^%d and its inverse-root image."
            % exponent
        )
        yield exponent, C, Hs


def projection(C, exp):
    P = I
    for a in (-3, 3, 10, -10):
        if a != exp:
            P = scale(mat(P, lin((C, 1), (I, -root(a)))), 1 / (root(exp) - root(a)))
    return P


def hdiag(exps, exp, at_v=False):
    """At exponent exp of C, recover H_ii from Tr(H C^j).
    Use consecutive j=0,-1 for pairs, j=0,-1,-2 for triples,
    j=1,0,-1,-2 for quadruples (at_v distinguishes the V output).
    The singleton has H=1.
    """
    z = [root(a) for a in exps]
    if len(z) == 1:
        return ONE
    if len(z) == 2:
        vals = [ZERO, z[0] * z[1]]
    elif len(z) == 3:
        vals = [-z[0] * z[1] * z[2], ZERO, sum(z)]
    else:
        vals = [ONE, ZERO, -ONE if at_v else ONE, sum(z)]
    j = exps.index(exp)
    h = moments([1 / a for a in z], vals)[j]
    return h / z[j] if len(z) == 4 else h


def pencil(exp, C, Hs):
    P = projection(C, exp)
    check(mat(P, P) == adj(P) == P and tr(P) == 2)
    Qs = []
    for k, H in enumerate(Hs):
        large, small = (
            ((-3, 3, -10, 10), (exp,))
            if k == 0
            else ((-3, -10, 10), (3, exp))
            if k in (1, 4)
            else ((3, -10, 10), (-3, exp))
        )
        alpha, beta = hdiag(large, exp), hdiag(small, exp)
        A = scale(lin((mm(P, H, P), 1), (P, -alpha)), 1 / (beta - alpha))
        check(mat(A, A) == adj(A) == A and tr(A) == 1, ("rank-one", exp, k))
        Qs.append(A)
    Z = scale(lin((P, 3), (Qs[0], 2), *((M, -2) for M in Qs[1:])), 1 / sqrt5)
    check(mat(Z, Z) == P and tr(Z) == 0 and Z == adj(Z))
    off = []
    for k, A in enumerate(Qs):
        sign = 1 if k == 0 else -1
        check(dp(Z, A) == sign / sqrt5)
        D = lin((A, 1), (P, -ONE / 2), (Z, -sign / (2 * sqrt5)))
        check(mat(D, D) == scale(P, ONE / 5) and mat(Z, D) == scale(mat(D, Z), -1))
        off.append(D)
    xs = [5 * dp(Qs[0], Qs[k]) / 2 - 1 for k in [1, 2]]
    check(
        xs[0] + xs[1] == ONE / 2
        and 4 * (xs[1] - xs[0]) * (xs[1] - xs[0]) == 15 - 6 * sqrt5
    )
    for k in [1, 2]:
        check(lin((off[k], 1), (off[-k], 1)) == scale(off[0], 2 * xs[k - 1]))
    for A, B in product(Qs, repeat=2):
        t = dp(A, B)
        check(t.alt() == t)
    alt = dp(mat(Qs[0], Qs[1]), Qs[2])
    check(alt.alt() == dp(mat(Qs[2], Qs[1]), Qs[0]) != alt)
    print(
        "Cubic corner",
        exp,
        "has the stated latitudes, phases and opposite orientations.",
    )
    return P, Z, Qs


P = 1801
check(all(P % n for n in range(2, isqrt(P) + 1)))
q0, w0, u0, v0 = 350, 1727, 1245, 914


def inv(n):
    return pow(n, -1, P)


def red(t):
    if isinstance(t, int):
        return t % P
    if isinstance(t, L):
        return (red(t.a) + u0 * red(t.b)) % P
    return sum(c * pow(-q0 * w0, j, P) for j, c in enumerate(t.v)) * inv(t.d) % P


check(pow(q0, 5, P) == pow(w0, 3, P) == 1 and red(q) == q0 and red(omega) == w0)
check((u0 * u0 - red(X) * u0 + 1) % P == 0 and red(v) == v0)
s5 = red(sqrt5)
ks = (inv(w0), w0)


def qp(n):
    return pow(q0, n % 5, P)


def add(row, key, value):
    b = (row.get(key, 0) + value) % P
    if b:
        row[key] = b
    else:
        row.pop(key, None)


def rank(rows):
    pivots = {}
    for row in rows:
        while row:
            key = max(row)
            t = row[key]
            if key not in pivots:
                pivots[key] = {i: (a * inv(t)) % P for i, a in row.items()}
                break
            for i, a in pivots[key].items():
                add(row, i, -t * a)
    return len(pivots)


def reversal(s, t):
    def term(row, coeff, *steps):
        # h_j^{a b} is recorded as (j,b), starting at the previous vertex a.
        a = s
        path = []
        for j, b in steps:
            if j % 5:
                path.append((j % 5, b))
            elif a != b:
                return
            a = b
        if a == t:
            add(row, tuple(path), coeff)

    def f(i, j, b):
        return -qp(-2 * j * j - i * j) * inv(s5 * ks[b]) % P

    def g(i, j, a):
        return -qp(2 * i * i + i * j) * ks[a] * inv(s5) % P

    for i, j in product(G, repeat=2):
        row = {}
        if i == j:
            term(row, 2 - red(phi))
        term(row, (1 - red(phi)) * f(i, j, t), (-i, t))
        term(row, (1 - red(phi)) * g(i, j, s), (j, t))
        for k, b in product(G, range(2)):
            term(row, f(i, k, b) * f(k, j, t), (-i, b), (-k, t))
            term(row, g(i, k, s) * g(k, j, b), (k, b), (j, t))
        yield row
    for i in range(1, 5):
        row = {}
        term(row, -1)
        for b in range(2):
            term(row, 1, (i, b), (-i, t))
        yield row


def paths():
    corners = list(product(range(2), repeat=2))
    rel = {(s, t): list(reversal(s, t)) for s, t in corners}
    for s, t in corners:
        rows = [a.copy() for a in rel[s, t]]
        for b, j in product(range(2), range(1, 5)):
            rows += [{((j, b),) + path: c for path, c in r.items()} for r in rel[b, t]]
            rows += [{path + ((j, t),): c for path, c in r.items()} for r in rel[s, b]]
        r = rank(rows)
        check(r == 292 - (s == t), ("paths", s, t, r))
        print("Reversal corner", s, t, "has rank", r, "modulo", P)


# Three contractions, after Fourier transform on the group indices.
d = 20 + 9 * sqrt5
types = range(4)
kap = [1 / omega, 1 / omega, omega, omega]
hs = ((1, u, v, 1 / v, 1 / u), (1, v, 1 / u, u, 1 / v))
hs = [p for h in hs for p in (h, [ONE / t for t in h])]
a = [q ** (2 * i * i % 5) for i in G]
gains = [
    [
        -kap[A] * sum(hs[A][j] * q ** ((-2 * j * j - i * j) % 5) for j in G) / 5
        for i in G
    ]
    for A in types
]


def bar(x):
    return x.bar() if isinstance(x, L) else x.gal(-1) if isinstance(x, K) else x


def equations(m):
    labels = [A for A in types if m[A]]
    cols = {
        (A, B, g): 5 * i + g
        for i, (A, B) in enumerate(combinations_with_replacement(labels, 2))
        for g in G
    }
    target = len(cols)
    rows = []

    def term(row, A, B, j, x):
        key = cols[min(A, B), max(A, B), j % 5]
        row[key] = row.get(key, ZERO) + x

    for A in labels:
        if m[A] == 2:
            for g in G:
                row = {}
                for j in G:
                    y = q ** (g * j % 5) / (kap[A] * a[g] * sqrt5)
                    z = -kap[A] * q ** (-g * j % 5) * a[j] / sqrt5
                    term(row, A, A, j, int(g == j) - y + z)
                rows.append(row)
        for j in G:
            row = {target: m[A] * (bar(gains[A][j]) / sqrt5 - int(j == 0) / d)}
            for B in labels:
                term(row, A, B, j, gains[B][j])
            rows.append(row)
    sigma = sum(m[A] * gains[A][0] for A in labels)
    check(sigma == 4 * (1 - 2 / sqrt5))
    for t in (1, 2):
        row = {target: (8 - sigma) * a[t] / d}
        for A, B, j in product(labels, labels, G):
            term(row, A, B, j, gains[A][(j + t) % 5] * gains[B][j - t])
        rows.append(row)

    change = {i: (cols[A, B, -g % 5], a[g]) for (A, B, g), i in cols.items()}
    change[target] = (target, ONE)
    for row in rows.copy():
        rows.append({change[i][0]: change[i][1] * bar(c) for i, c in row.items()})
    return rows, cols


def multiplicities():
    for n, j in product((0, 2, 4), repeat=2):
        if n == j == 2:
            continue
        m = [n, 4 - n, j, 4 - j]
        rows, cols = equations(m)
        r = rank([{i: red(v) for i, v in row.items() if red(v)} for row in rows])
        check(r == len(cols) + 1, ("multiplicities", m, r))
        print("Multiplicities", m, "have full augmented rank", r, "modulo", P)


if __name__ == "__main__":
    for data in models():
        pencil(*data)
    paths()
    multiplicities()
