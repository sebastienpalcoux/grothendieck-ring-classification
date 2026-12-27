
"""Verify Izumi's C5+40 equations by direct rational polynomial arithmetic.

Run python3 -EBS independent/c5.py. The cubic contraction uses c5.cpp.
The input consists only of the three tables in the adjacent izumi40.tex.
"""
from functools import cache, lru_cache
from itertools import product
from math import gcd, lcm
from os import environ
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

if not __debug__:
    raise RuntimeError("Run without -O or -OO")


def main():
    directory = Path(__file__).resolve().parent
    indices = range(64)
    unit = (1,) + (0,) * 63

    # Basis z^j rho^b X^c, numbered j + 16*b + 32*c.
    # z = exp(2 pi i / 60), X = 60 x. Impose only Phi_60(z) = 0,
    # rho^2 = phi and X^2 = xsq. The last two right sides lie in Z[z].
    @cache
    def power(n):
        # z^16 = -z^14 + z^10 + z^8 + z^6 - z^2 - 1.
        assert n >= 0
        p = [0] * max(16, n + 1)
        p[n] = 1
        for j in range(n, 15, -1):
            t = p[j]
            p[j - 2] -= t
            p[j - 6] += t
            p[j - 8] += t
            p[j - 10] += t
            p[j - 14] -= t
            p[j - 16] -= t
        return tuple(p[:16])

    assert power(60) == unit[:16]
    assert all(power(j) != power(60) for j in range(1, 60))

    def sparse(values):
        return tuple((j, x) for j, x in enumerate(values) if x)

    def cyclotomic_product(a, b):
        out = [0] * 16
        for i, u in sparse(a):
            for j, v in sparse(b):
                for k, w in sparse(power(i + j)):
                    out[k] += w * u * v
        return tuple(out)

    @cache
    def monomial_product(i, j):
        block = (i ^ j) & 48
        out = power(i % 16 + j % 16)
        if i & j & 16:
            out = cyclotomic_product(out, phi.val[:16])
        if i & j & 32:
            out = cyclotomic_product(out, xsq.val[:16])
        return tuple((block + k, w) for k, w in sparse(out))

    class Element:
        """An integer coefficient vector with one positive denominator."""
        __slots__ = ("den", "val", "terms")

        def __init__(self, values, den=1):
            if isinstance(values, int):
                values = (values,) + unit[1:]
            assert den > 0 and len(values) == 64
            common = gcd(den, *values)
            self.den = den // common
            self.val = tuple(n // common for n in values)
            self.terms = sparse(self.val)

        def __bool__(self):
            return bool(self.terms)

        def __hash__(self):
            return hash((self.den, self.terms))

        def __eq__(self, b):
            if isinstance(b, int):
                b = Element(b)
            return self.den == b.den and self.terms == b.terms

        def __neg__(self):
            return Element(tuple(-n for n in self.val), self.den)

        def __add__(self, b):
            if not b:
                return self
            if isinstance(b, int):
                b = Element(b)
            if not self:
                return b
            den = lcm(self.den, b.den)
            x, y = den // self.den, den // b.den
            out = [0] * 64
            for j, n in self.terms:
                out[j] = n * x
            for j, n in b.terms:
                out[j] += n * y
            return Element(out, den)

        __radd__ = __add__

        def __sub__(self, b):
            return self + (-b)

        def __rsub__(self, b):
            return (-self) + b

        def __mul__(self, b):
            if isinstance(b, int):
                return Element(tuple(n * b for n in self.val), self.den)
            if not self or not b:
                return zero
            return multiply(self, b)

        __rmul__ = __mul__

        def __truediv__(self, b):
            assert isinstance(b, int) and b > 0
            return Element(self.val, self.den * b)

        def __pow__(self, k):
            assert k >= 0
            return one if not k else self * (self ** (k - 1))

        @cache
        def bar(self):
            # rho and X are real. Conjugate z only.
            out = [0] * 64
            for j, v in self.terms:
                for k, u in sparse(power(-(j % 16) % 60)):
                    out[(j & 48) + k] += v * u
            return Element(out, self.den)

    @lru_cache(maxsize=60000)
    def multiply(a, b):
        out = [0] * 64
        for i, u in a.terms:
            for j, v in b.terms:
                factor = u * v
                for k, w in monomial_product(i, j):
                    out[k] += factor * w
        return Element(out, a.den * b.den)

    zero, one = Element(0), Element(1)

    def z(t):
        return Element(power(t % 60) + unit[16:])

    basis = [Element(tuple(int(i == j) for i in indices)) for j in indices]
    q, xi, zeta, imag = z(12), z(10), z(5), z(15)
    L = 1 + 2 * (q + q.bar())
    phi = (1 + L) / 2
    V = zeta + zeta.bar()
    W = (4 * q - L + 1) * (-imag)
    xsq = 15 * (-120 + 60 * L + V * (3 * L - 5) * W) / 2
    assert phi.den == xsq.den == 1 and xsq.bar() == xsq
    assert L**2 == 5 and V**2 == 3 and W**2 == 10 + 2 * L
    assert imag**2 == -1 and xi**3 == -1 and zeta**2 == xi
    rho, X = basis[16], basis[32]
    assert rho**2 == phi and X**2 == xsq
    x = X / 60
    y = x * (V * (L + 1) * W - 4 * L - 8) * (phi - 1) / 8
    assert y**2 == (-120 + 60 * L - V * (3 * L - 5) * W) / 480
    d, invd = 20 + 9 * L, (9 * L - 20) / 5
    assert invd * d == 1 and d * d == 5 + 40 * d
    sqinv = L * V / 15
    H = rho * (phi - 1)**2 * sqinv
    assert sqinv**2 * 15 == 1 and H**2 == (L - 2) / 15

    G, I = range(5), range(8)
    c = [xi] * 4 + [xi.bar()] * 4
    eps = [(-1)**i for i in I]
    dual = [i ^ 1 for i in I]
    a = [q**(2 * g * g % 5) for g in G]
    assert sum(a) == -L
    for u, v in product(G, repeat=2):
        assert a[u] * a[v] == q**(u * v % 5) * a[(u + v) % 5]
    for r in I:
        assert c[r] == c[dual[r]] and c[r]**3 == -1
        assert eps[r] * eps[dual[r]] == -1

    # Read the three tables and close each seed under the printed rules.
    vals = [None] + [
        w * zeta**k
        for w in (H, phi * H, sqinv, (phi - 1) * sqinv)
        for k in range(12)
    ]
    vals += [
        (5 - 3 * L) / 10,
        imag * (L - 2) * sqinv,
        -imag * (L - 2) * sqinv,
        (5 - 2 * L) / 10 + imag * sqinv / 2,
        (5 - 2 * L) / 10 - imag * sqinv / 2,
    ]
    odd = [None] + [rho**j * zeta**k for j in range(5) for k in range(12)]
    data = (directory.parent / "izumi40.tex").read_text(encoding="utf-8")
    data = data.split(r"\begin{verbatim}")[1].split(r"\end{verbatim}")[0]
    A, U, T = {}, {}, {}
    tables = {"A": (A, None), "S1": (U, xi), "S5": (T, xi.bar())}
    counts = dict.fromkeys(tables, 0)
    for token in data.split():
        if token in tables:
            name = token
            table, lam = tables[name]
            continue
        counts[name] += 1
        index, code = token.split("/")
        key = tuple(map(int, index))
        assert key not in table and len(key) == 4 and all(i in I for i in key)
        values = vals if lam is None else odd
        assert 0 < int(code) < len(values)
        queue = [(key, values[int(code)])]
        while queue:
            key, v = queue.pop()
            if key in table:
                assert table[key] == v
                continue
            table[key] = v
            r, s, t, u = key
            er, es, et, eu = (eps[j] for j in key)
            queue.append((
                (dual[t], dual[u], dual[r], dual[s]),
                c[r] * c[t].bar() * v * (er * es * et * eu),
            ))
            queue.append(((t, dual[s], r, dual[u]), v.bar() * (es * eu)))
            if lam is not None:
                queue.append((
                    (s, dual[t], dual[r], u),
                    lam * c[u].bar() * v * (-er * et),
                ))
    assert tuple(counts.values()) == (100, 18, 18)
    assert tuple(map(len, (A, U, T))) == (392, 396, 396)

    # R acts on the group coordinate. The index rotation is written as
    # a pushforward, using the inverse of the permutation in the formula.
    R = [[L * z(12 * (g * h - 2 * g * g)) / 5 for h in G] for g in G]

    def fourier(vector):
        return [sum(u * w for u, w in zip(row, vector)) for row in R]

    def rotate(table):
        return {
            (dual[t], r, dual[s], u): -eps[dual[t]] * eps[dual[s]] * c[u] * v
            for (r, s, t, u), v in table.items()
        }

    Ar = rotate(A)
    Arr = rotate(Ar)
    assert rotate(Arr) == {key: -v for key, v in A.items()}

    def project(lam, vector):
        w = fourier(vector)
        u = fourier(w)
        assert fourier(u) == [-p for p in vector]
        return [
            (p + lam.bar() * f + lam.bar()**2 * g) / 3
            for p, f, g in zip(vector, w, u)
        ]

    delta = [one, zero, zero, zero, zero]
    alt = [zero, imag * q.bar(), zero, zero, -imag * q.bar()]
    assert all(not v for v in project(-one, alt))
    B = {}
    keys = list(product(I, repeat=4))
    for lam, scalar, table in ((xi, x, U), (-one, zero, {}), (xi.bar(), y, T)):
        f, h = project(lam, delta), project(lam, alt)
        den = ((5 + 2 * L) if lam == -1 else (5 - L) / 4) * 3
        assert f[0] * den == 1
        for key in keys:
            Ap = (
                A.get(key, zero)
                + lam.bar() * Ar.get(key, zero)
                + lam.bar()**2 * Arr.get(key, zero)
            ) / 3
            if not Ap and key not in table:
                continue
            for g in G:
                v = f[g] * den * Ap + h[g] * scalar * table.get(key, zero)
                pos = (g,) + key
                B[pos] = B.get(pos, zero) + v
    B = {key: v for key, v in B.items() if v}
    assert {key[1:]: v for key, v in B.items() if key[0] == 0} == A
    assert len(B) == 2216
    D = lcm(*(v.den for v in B.values()))
    assert D == 900
    print("Rebuilt 2216 nonzero entries from 136 seeds. Common denominator 900.", flush=True)

    def value(g, r, s, t, u):
        return B.get((g % 5, r, s, t, u), zero)

    # Izumi (8.15) through (8.23), with all characters trivial.
    for r, s, t, u in keys:
        row = [value(g, r, s, t, u) for g in G]
        for g, f in enumerate(fourier(row)):
            v = row[g]
            assert f == -eps[r] * eps[t] * c[u] * value(g, s, dual[t], dual[r], u)
            assert v.bar() == (
                eps[s] * eps[u] * a[g] * value(-g, t, dual[s], r, dual[u])
            )
            assert v.bar() == (
                eps[t] * eps[r] * c[r] * c[t].bar() * a[g]
                * value(-g, dual[r], u, dual[t], s)
            )
            assert v == (
                eps[r] * eps[s] * eps[t] * eps[u] * c[t] * c[r].bar()
                * value(g, dual[t], dual[u], dual[r], dual[s])
            )
    for i, j in product(I, repeat=2):
        assert sum(value(0, k, i, k, j) for k in I) == -invd * (i == j)
        assert sum(value(0, i, k, j, k) for k in I) == -invd * (i == j)
    for g in G:
        for i, j, k, l in keys:
            target = Element(int(i == k and j == l)) / 5
            if g == 0 and i == j and k == l:
                target -= invd
            assert sum(
                value(g, t, i, s, j).bar() * value(g, t, k, s, l)
                for t, s in product(I, repeat=2)
            ) == target
            assert sum(
                value(g, i, t, j, s).bar() * value(g, k, t, l, s)
                for t, s in product(I, repeat=2)
            ) == target
    print("Verified (8.15) through (8.23) in the rational quotient.", flush=True)

    # Scale (8.24) by D^3. The three vectors below represent the values,
    # their conjugates, and the middle term with all its signs and phases.
    numbers = {}

    def number(v):
        assert v.den == 1
        return numbers.setdefault(v, len(numbers))

    assert number(zero) == 0
    regular = [number(value(g, *key) * D) for g in G for key in keys]
    adjoint = [number(value(g, *key).bar() * D) for g in G for key in keys]
    middle = [
        number(c[r] * c[t].bar() * value(g, dual[r], u, dual[t], s)
               * (eps[r] * eps[t] * D))
        for g in G for r, u, t, s in keys
    ]
    phase = [number(q**((-h * k) % 5) * D) for h, k in product(G, repeat=2)]
    constants = [c[u] * invd * L * D**3 / 5 for u in I]
    assert all(v.den == 1 for v in constants)

    def write_data(out):
        # One multiplication matrix per distinct integer coefficient.
        # Store each column by its nonzero (index, coefficient) pairs.
        C = max(abs(w) for v in numbers for w in v.val)
        C0 = max(abs(w) for v in constants for w in v.val)
        M = 0
        print(len(numbers), file=out)
        for v in numbers:
            print(*v.val, file=out)
            rows = [0] * 64
            for monomial in basis:
                column = v * monomial
                assert column.den == 1
                for j, w in column.terms:
                    rows[j] += abs(w)
                print(len(column.terms), *(x for pair in column.terms for x in pair), file=out)
            M = max(M, max(rows))
        for row in (regular, adjoint, middle, phase):
            print(*row, file=out)
        for v in constants:
            print(*v.val, file=out)
        # At each output the left side has at most 5*8^3 terms,
        # the right side at most 8 more, with one constant.
        bound = (5 * 8**3 + 8) * C * M**2 + C0
        assert M >= 1 and bound < 2**63
        print("Cubic integer bound", bound, flush=True)

    with TemporaryDirectory() as work:
        datafile = Path(work) / "coefficients.txt"
        with datafile.open("w", encoding="ascii") as out:
            write_data(out)
        run(
            ["g++", "-std=c++17", "-O3", "-Wall",
             "-fsanitize=signed-integer-overflow", "-fno-sanitize-recover=all",
             str(directory / "c5.cpp"), "-o", "c5"],
            cwd=work, env=dict(environ, TMPDIR=work), check=True,
        )
        with datafile.open("r", encoding="ascii") as source:
            run(["./c5"], cwd=work, stdin=source, check=True)


if __name__ == "__main__":
    main()
