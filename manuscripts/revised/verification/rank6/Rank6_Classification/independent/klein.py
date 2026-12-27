
"""Direct fusion-tree verification of the rank-twelve Klein construction.

Run python3 -EBS independent/klein.py. The large contractions use klein.cpp.
The input consists only of the six matrices in the adjacent fourcoeff.tex.
"""
from collections import defaultdict
from functools import cache
from itertools import product
from os import environ
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

if not __debug__:
    raise RuntimeError("Run without -O or -OO")


def main():
    directory = Path(__file__).resolve().parent
    # A carrier (i,b) has label 2i+b, where i is twice the Ising spin.
    # Add 6 for the second copy. A channel is the intermediate carrier
    # in the product of the original two carriers and a copy index in H.
    R = range(12)
    H = {}
    for i, j, s in product(range(2), repeat=3):
        if i == j == 1:
            H[i, j, s] = ((1,), (2, 2, 3, 3))[s]
        else:
            H[i, j, s] = (0,) if i + j == s else ()

    @cache
    def outcomes(a, b):
        i, j = a // 2, b // 2
        spins = range(abs(i - j), min(i + j, 4 - i - j) + 1, 2)
        return tuple(2 * h + ((a ^ b) & 1) for h in spins)

    M = {}
    for x, y in product(R, repeat=2):
        i, j = x // 6, y // 6
        products = defaultdict(list)
        for p in outcomes(x % 6, y % 6):
            for k in (0, 1):
                for l, h in enumerate(H[i, j, k]):
                    for z in outcomes(p, h):
                        products[z + 6 * k].append((p, l))
        M[x, y] = {k: tuple(v) for k, v in products.items()}

    def paths(x, y, z):
        d = defaultdict(list)
        for u, mu in M[x, y].items():
            for t, nu in M[u, z].items():
                d[t].extend((u, a, b) for a, b in product(mu, nu))
        return d

    triples = {
        (x, y, z, t): len(row)
        for x, y, z in product(R, repeat=3)
        for t, row in paths(x, y, z).items()
    }
    assert len(triples) == 5064 and max(triples.values()) == 34

    # Integer polynomial arithmetic. z = exp(pi i / 24), W = 3r.
    # z^16 = z^8 - 1 and W^2 = 6(-2 + 2 sqrt(2) - sqrt(3) + sqrt(6)).
    # Basis z^i W^j numbered i + 16j, with j = 0,1.
    @cache
    def power(n):
        if n < 0 or n >= 48:
            return power(n % 48)
        if n < 16:
            return tuple(int(j == n) for j in range(16))
        return tuple(v - u for v, u in zip(power(n - 8), power(n - 16)))

    def add(a, b):
        return tuple(x + y for x, y in zip(a, b, strict=True))

    def scale(a, d):
        return tuple(x * d for x in a)

    def sparse(a):
        return tuple((j, w) for j, w in enumerate(a) if w)

    def cyclotomic_product(a, b):
        v = [0] * 16
        for i, x in sparse(a):
            for j, y in sparse(b):
                for h, t in sparse(power(i + j)):
                    v[h] += x * y * t
        return tuple(v)

    rt2 = add(power(6), power(-6))
    rt3 = add(power(4), power(-4))
    W2 = scale(add(
        add(scale(power(0), -2), scale(rt2, 2)),
        add(scale(rt3, -1), cyclotomic_product(rt2, rt3)),
    ), 6)
    assert cyclotomic_product(rt2, rt2) == scale(power(0), 2)
    assert cyclotomic_product(rt3, rt3) == scale(power(0), 3)
    zero = (0,) * 32

    def embed(a, j=0):
        assert len(a) == 16 and j in (0, 1)
        return a + zero[:16] if j == 0 else zero[:16] + a

    one = embed(power(0))

    @cache
    def multiply_basis(i, j):
        f = power(i % 16 + j % 16)
        if i >= 16 and j >= 16:
            f = cyclotomic_product(f, W2)
        return sparse(embed(f, (i ^ j) // 16))

    @cache
    def mul(a, b):
        v = [0] * 32
        for i, x in sparse(a):
            for j, y in sparse(b):
                for l, t in multiply_basis(i, j):
                    v[l] += x * y * t
        return tuple(v)

    @cache
    def bar(a):
        v = [0] * 32
        for i, x in sparse(a):
            for k, w in sparse(power(-(i % 16))):
                v[i - i % 16 + k] += w * x
        return tuple(v)

    # Interpret the six printed matrices after multiplying them by 18.
    # Each word starts with a prefactor, followed by coefficients at z^(2j).
    def decode(word):
        if word == ".........":
            return zero
        assert len(word) == 9 and word[0] in "ABCD"
        v = zero
        for j, char in enumerate(word[1:]):
            if char == ".":
                continue
            assert char.upper() in "ABCDEFGHIJKLMNOPQR"
            d = (1 if char.isupper() else -1) * (ord(char.upper()) - 64)
            p = power(2 * j + int(word[0] in "BD"))
            w = int(word[0] in "CD")
            v = add(v, embed(scale(p, d if w else 3 * d), w))
        return v

    data = (directory.parent / "fourcoeff.tex").read_text(encoding="utf-8")
    data = data.split(r"\begin{verbatim}")[1].split(r"\end{verbatim}")[0]
    labels = [(0, 2), (0, 3), (1, 0), (1, 1), (1, 4), (1, 5)]
    alpha = {}
    for key, block in zip(labels, data.strip().split("\n\n"), strict=True):
        mat = [[decode(s) for s in row.split()] for row in block.splitlines()]
        t, z = key
        keys = []
        for s in (0, 1):
            for l, h in enumerate(H[1, 1, s]):
                for m, k in enumerate(H[s, 1, t]):
                    if z in outcomes(h, k):
                        keys.append((s, l, m))
        assert len(keys) == len(mat) and all(len(row) == len(mat) for row in mat)
        alpha[key] = {
            (to, src): v
            for to, row in zip(keys, mat)
            for src, v in zip(keys, row)
        }
    corner = cyclotomic_product(power(-6), add(scale(power(0), -54), scale(rt2, 36)))
    assert alpha[1, 1][(0, 0, 0), (0, 0, 0)] == embed(corner)

    @cache
    def carrier_F(a, b, c, d, l, r):
        """Return (e,k) for a carrier F entry (-1)^e / sqrt(2)^k."""
        assert l in outcomes(a, b) and r in outcomes(b, c)
        assert d in outcomes(l, c) and d in outcomes(a, r)
        e = (a & b & c) & 1
        t = sorted((a // 2, b // 2, c // 2))
        if t == [1, 1, 1]:
            e ^= int(l // 2 == 0 and r // 2 == 0)
            return e, 1
        if t == [1, 1, 2] and d // 2 == 2:
            e ^= 1
        if t == [1, 2, 2] and d // 2 == 1:
            e ^= 1
        return e, 0

    def casimir(j):
        return j * (j + 2)

    def braid(a, b, p):
        """Exponent at exp(pi i / 8)."""
        i, j, k = a // 2, b // 2, p // 2
        diff = casimir(k) - casimir(i) - casimir(j)
        assert diff % 2 == 0 and (i + j - k) % 2 == 0
        return (8 * ((i + j - k) // 2) + diff // 2 + 4 * (a & b & 1)) % 16

    @cache
    def phase(n, u):
        # Value 8 z^(3n) / sqrt(2)^u.
        assert 0 <= u <= 6
        p = power(3 * n)
        if u % 2:
            p = cyclotomic_product(p, rt2)
        return scale(embed(p), 8 // 2**((u + 1) // 2))

    D = 18 * 8

    @cache
    def join(x, y, z, t):
        """Matrix of the full associator scaled by D, indexed by initial and final paths."""
        i, j, k, o = x // 6, y // 6, z // 6, t // 6
        a, b, c, d = x % 6, y % 6, z % 6, t % 6
        initial = paths(x, y, z)[t]
        final = [
            (m, r, s)
            for m, r0 in M[y, z].items()
            for r, s in product(r0, M[x, m].get(t, ()))
        ]
        assert len(initial) == len(final)
        left, right = defaultdict(list), defaultdict(list)

        # Move h past c by c_{c,h}^{-1}, then change parentheses.
        # The left tree ((((ab)h)c)g) becomes (((ab)c)(hg)).
        for key in initial:
            l, (p, r), (q, s) = key
            h = H[i, j, l // 6][r]
            g = H[l // 6, k, o][s]
            for w in outcomes(h, c):
                if q not in outcomes(p, w):
                    continue
                e, u = carrier_F(p, h, c, q, l % 6, w)
                for A in outcomes(p, c):
                    if q not in outcomes(A, h):
                        continue
                    e1, u1 = carrier_F(p, c, h, q, A, w)
                    for v in outcomes(h, g):
                        if d not in outcomes(A, v):
                            continue
                        e2, u2 = carrier_F(A, h, g, d, q, v)
                        n = 8 * (e + e1 + e2) - braid(c, h, w)
                        left[A, v].append((key, p, (l // 6, r, s), n, u + u1 + u2))

        # The right tree ((a((bc)h))g) becomes ((a(bc))(hg)).
        # Its change of basis is real orthogonal, so we use its transpose.
        for key in final:
            m, (p, r), (q, s) = key
            h = H[j, k, m // 6][r]
            g = H[i, m // 6, o][s]
            for A in outcomes(a, p):
                if q not in outcomes(A, h):
                    continue
                e, u = carrier_F(a, p, h, q, A, m % 6)
                for v in outcomes(h, g):
                    if d not in outcomes(A, v):
                        continue
                    e1, u1 = carrier_F(A, h, g, d, q, v)
                    right[A, v].append((key, p, (m // 6, r, s), 8 * (e + e1), u + u1))

        # Match the carrier output A and the coefficient output v.
        # The remaining transformations are the carrier associator and alpha.
        result = defaultdict(lambda: zero)
        unit = scale(one, 18)
        assert left.keys() == right.keys()
        for (A, v), entries in left.items():
            for source, p, col, n, e in entries:
                for dest, p2, row, n2, e2 in right[A, v]:
                    if i == j == k == 1:
                        coeff = alpha[o, v][row, col]
                        if coeff == zero:
                            continue
                    else:
                        # At most one of h,g has a choice of copies.
                        if sum(col[1:]) != sum(row[1:]):
                            continue
                        coeff = unit
                    f0, f1 = carrier_F(a, b, c, A, p, p2)
                    s = phase((n + n2 + 8 * f0) % 16, e + e2 + f1)
                    result[source, dest] = add(result[source, dest], mul(s, coeff))
        return {key: v for key, v in result.items() if v != zero}

    # Every rigidity corner has magnitude 1/d_a. The other copy
    # contributes the factor (3-2 sqrt(2))^2 in the squared magnitude.
    for a in R:
        d, = [y for y in R if 0 in M[a, y]]
        assert len(M[a, d][0]) == len(M[d, a][0]) == 1
        assert list(M[a, 0]) == list(M[0, a]) == [a]
        src = (0, M[a, d][0][0], M[0, a][a][0])
        dst = (0, M[d, a][0][0], M[a, 0][a][0])
        h = join(a, d, a, a)[src, dst]
        expected = scale(one, D**2)
        if a // 6:
            expected = mul(expected, embed(add(scale(power(0), 17), scale(rt2, -12))))
        if a % 6 in (2, 3):
            assert all(n % 2 == 0 for n in expected)
            expected = tuple(n // 2 for n in expected)
        assert mul(h, bar(h)) == expected

    def grade(x):
        return ((x % 6) // 2 + x // 6) % 2

    for i, j in product(R, repeat=2):
        assert all(grade(k) == (grade(i) ^ grade(j)) for k in M[i, j])
    even = [x for x in R if grade(x) == 0]
    assert even == [0, 1, 4, 5, 8, 9]
    for i, j in product(even, repeat=2):
        if max(i, j) < 6:
            target = {i ^ j: 1}
        elif min(i, j) < 6:
            target = {max(i, j) ^ (min(i, j) % 2): 1}
        elif i == j:
            target = {1: 1, 5: 1, 8: 4, 9: 4}
        else:
            target = {0: 1, 4: 1, 8: 4, 9: 4}
        assert {x: len(t) for x, t in M[i, j].items()} == target

    matrices = {}
    for x, y, z, t in triples:
        matrix = join(x, y, z, t)
        if 0 in (x, y, z):
            # The only nontrivial channel must agree on both sides.
            assert len(matrix) == triples[x, y, z, t]
            for (src, dst), v in matrix.items():
                assert v == scale(one, D)
                if y == 0:
                    assert src[2] == dst[2]
                elif x == 0:
                    assert src[2] == dst[1]
                else:
                    assert src[1] == dst[2]
        for (src, dst), v in matrix.items():
            matrices[x, y, z, t, src, dst] = v
    print("Verified all 12 duality corners, units, grading and the R'(4) tensor.", flush=True)
    numbers = {v: j for j, v in enumerate(sorted(set(matrices.values())))}
    assert len(matrices) == 144768 and len(numbers) == 3060

    def shape(v):
        # Split coefficients into four blocks by the two exponent parities.
        # The C++ residuals retain all four blocks. Each individual entry
        # uses just one, as checked here on the original 32 coordinates.
        tags = {(n % 2) + 2 * (n // 16) for n in range(32) if v[n]}
        assert len(tags) == 1
        tag = tags.pop()
        return tag, tuple(v[j * 2 + tag % 2 + 16 * (tag // 2)] for j in range(8))

    def write_data(out):
        C, B = 0, 0
        print(len(numbers), len(matrices), D, file=out)
        for v in numbers:
            tag, vec = shape(v)
            print(tag, *vec, file=out)
            C = max(C, max(map(abs, vec)))
            for w in (v, bar(v)):
                for n in range(4):
                    rows = [0] * 8
                    for j in range(8):
                        monomial = [0] * 32
                        monomial[2 * j + n % 2 + 16 * (n // 2)] = 1
                        t, column = shape(mul(w, tuple(monomial)))
                        assert t == (tag ^ n)
                        print(*column, file=out)
                        for l, c0 in enumerate(column):
                            rows[l] += abs(c0)
                    B = max(B, max(rows))

        # F magnitudes here refer to integer coefficients, before dividing by D.
        # Every matrix column has at most 34 entries. A fixed pentagon entry
        # therefore uses at most 34^2 long terms and 34 short terms.
        n = max(triples.values())
        bound = C * B**2 * n**2 + C * B * n * D + C * B * n + D**2
        assert C >= 1 and B >= 1 and bound < 2**63
        print("Pentagon integer bound", bound, flush=True)
        for a, b, c in product(R, repeat=3):
            print(len(M[a, b].get(c, ())), file=out)
        for (x, y, z, t, src, dst), v in matrices.items():
            u, mu, nu = src
            w, lam, delta = dst
            print(x, y, z, t,
                  u, M[x, y][u].index(mu), M[u, z][t].index(nu),
                  w, M[y, z][w].index(lam), M[x, w][t].index(delta),
                  numbers[v], file=out)

    with TemporaryDirectory() as work:
        datafile = Path(work) / "fusion-trees.txt"
        with datafile.open("w", encoding="ascii") as out:
            write_data(out)
        run(
            ["g++", "-std=c++17", "-O3", "-Wall",
             "-fsanitize=signed-integer-overflow", "-fno-sanitize-recover=all",
             str(directory / "klein.cpp"), "-o", "klein"],
            cwd=work, env=dict(environ, TMPDIR=work), check=True,
        )
        with datafile.open("r", encoding="ascii") as source:
            run(["./klein"], cwd=work, stdin=source, check=True)


if __name__ == "__main__":
    main()
