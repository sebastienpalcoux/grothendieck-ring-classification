"""Quartic dimension field in rank six. Run python3 -B quartic.py.

The arguments establishing that these are exhaustive finite calculations
are in 'The finite calculation in degree four' and 'The large positive
case'. Set an optional first argument to the path of rings.json.
Only the final identification uses that catalogue.
"""

import json
import sys
from collections import Counter
from fractions import Fraction as F
from itertools import permutations, product
from math import gcd, isqrt, prod
from pathlib import Path

from quartic_fields import ONE, Field, fields, minus, quadratic_rays, scale, square_root
from quartic_lattice import positive_tables
from quartic_spectra import descent, ordinary_spectra

if not __debug__:
    raise RuntimeError("Use Python with assertions enabled")

ERR = F(1, 10**14)
U = 10**9


def sqrtup(v):
    assert v >= 0
    return F(isqrt(U * U * v.numerator // v.denominator) + 1, U)


def H2(ds, j, l, m):
    a, b, c = ds
    d = ds[j]
    if d % 2 == 0:
        return F(max(l * l, 4 * m * m), d)
    if j and b == c:
        if a % 8 == 5:
            return F(l * l + m * m, d)
        assert (a, d) == (17, 17)
        e = -1
    else:
        e = 1 if d % 8 == 1 else -1
    return F(max((l + e * m) ** 2, (-F(l, 2) + e * m) ** 2, m * m), d)


LMS = [(F(l, 2), 1) for l in (0, 2, 4, 5, 6, 7, 8, 10, 12, 16, 20, 30, 60)]
LMS += [(1, 0), (1, -1), (2, -1)]


def H(ds, l, m):
    return sum(sqrtup(H2(ds, j, l, m)) for j in range(3))


def check(tests, s, Q, L, h=0, vals=(0, 0, 1)):
    if Q > 1 or Q < max(
        F(5, 3) - 2 * s,
        2 * s - 1,
        3 * L - 1 - s,
        1 - 4 * (1 - s) + 2 * (1 - s) ** 2 / (1 - L),
    ):
        return False
    v, z, N = vals
    for l, m, squares in tests:
        terms = squares[:]
        if h:
            terms[h - 1] -= F(2 * (l * v + m * z) ** 2, N)
            if terms[h - 1] < 0:
                return False
        if l * s + m * Q > sum(sqrtup(u) for u in terms) + ERR:
            return False
    return True


def parity(ds, n):
    a, b, c = ds
    v = prod(ds) * n
    # Allow odd valuations at all candidates for total ramification,
    # including two when all three quadratic subfields ramify there.
    allowed = a if b == c else (2 if all(d % 2 == 0 for d in ds) else 1)
    while gcd(v, allowed) > 1:
        v //= gcd(v, allowed)
    return bool(square_root(v))


def tvals(m, f):
    if f % 2:
        return (m,)
    return [
        t
        for t in range(-f, f + 1, 2)
        if 8 * t * t + (m * f - 4 * t) ** 2 <= 2 * m * f * f
    ]


def rational(ds, tests):
    for f in range(4, 9):
        for g in range(f, 100):
            s = 1 - F(1, f) - F(1, g)
            if s > F(751, 1000):
                continue
            L = s * s + F(4, f**2) + F(4, g**2)
            if parity(ds, f * g):
                for u, v in product(tvals(1, f), tvals(1, g)):
                    Q = 1 - F(u, f) - F(v, g)
                    if check(tests, s, Q, L):
                        yield f, g, 0, u, v
            if f == g:
                for h in {4: [-4], 5: [5], 6: [], 7: [-7], 8: [8, -8]}[f]:
                    if not parity(ds, f * g * abs(h)):
                        continue
                    for u in tvals(2, f):
                        if check(tests, s, 1 - F(u, f), L):
                            yield f, g, h, u, 0


def mixed(ds, tests):
    for h in ds if ds[1] != ds[2] else ds[:1]:
        j = ds.index(h) + 1
        for m, u, v, _ in quadratic_rays(h, 100, 1):
            if v <= 0:
                continue
            for k in range(1, 199 // u + 1):
                T, N = k * u, k * k * m
                if T < 2 * h or T % h:
                    continue
                s = 1 - F(T, N)
                if not F(1, 2) <= s <= F(751, 1000) or 2 * (h * k * v) ** 2 > N * N:
                    continue
                L = s * s + 2 * (1 - s) ** 2
                for a in range(-isqrt(6 * T), isqrt(6 * T) + 1):
                    for b in range(-isqrt(6 * T // h), isqrt(6 * T // h) + 1):
                        if (a - b * h) % 2:
                            continue
                        Q = 1 - F(a * T - b * h * k * v, 2 * N)
                        difference = (2 * v * k, a * k * v - b * T, F(4 * N * N, h))
                        if check(tests, s, Q, L, j, difference):
                            yield h, T, N, a, b, Q


def support(x, y, h, s, Q, R):
    t, u = [v[0] - v[1] + v[2] - v[3] for v in (x, y)]
    a, b = x[0] - x[2], x[1] - x[3]
    c, d = y[0] - y[2], y[1] - y[3]
    pairs = ((1, 1), (-F(1, 2), 1), (0, -1))
    H5 = max(
        (j * k * t - l * k * u - j * h) ** 2 / F(5)
        for j, l in pairs
        for k in (1, -F(1, 3), 0)
    )
    H15 = max(
        [h * h / F(5)]
        + [((j * a - l * d) ** 2 + (j * b + l * c) ** 2) / F(15) for j, l in pairs]
    )
    return (s * sum(x) + Q * sum(y) + R * h - sqrtup(H5) - 2 * sqrtup(H15)) / 4 - ERR


def large():
    print("Large positive dimensions")
    rows = [ds for ds in fields() if H(ds, 2, 1) + ERR >= F(5, 3)]
    assert len(rows) == 9
    for ds in rows:
        assert H(ds, 3, 1) + ERR < F(2752, 1000)
        assert H(ds, 4, 1) + ERR < F(3472, 1000)
        assert max(H2(ds, j, 4, 1) for j in range(3)) <= 2
        tests = [(l, m, [H2(ds, j, l, m) for j in range(3)]) for l, m in LMS]
        r, p = list(rational(ds, tests)), list(mixed(ds, tests))
        print(ds, "rational", r, "mixed", p)
        assert all((h, T, N, Q) == (5, 15, 45, F(1, 3)) for h, T, N, a, b, Q in p)
        for f, g, h, a, b in r:
            if (f, g, h) == (5, 5, 0):
                assert ds in ((5, 15, 15), (5, 8, 40))
            elif (f, g, h, a, b) == (6, 6, 0, 2, 2):
                assert ds in (
                    (5, 15, 15),
                    (5, 8, 40),
                    (5, 20, 20),
                    (8, 16, 16),
                    (8, 12, 24),
                    (5, 12, 60),
                )
            else:
                assert ds == (5, 15, 15)
                assert (f, g, h, a, b) in (
                    (4, 5, 0, 0, 1),
                    (4, 16, 0, 0, 6),
                    (4, 20, 0, 0, 8),
                    (6, 6, 0, 0, 2),
                    (6, 6, 0, 2, 0),
                    (5, 5, 5, 2, 0),
                )
    l, m = F(29, 20), F(47, 50)
    for s, Q in [
        (F(11, 20), F(4, 5)),
        (F(11, 16), F(5, 8)),
        (F(7, 10), F(3, 5)),
        (F(3, 5), F(3, 5)),
    ]:
        val = support([l, 0, 0, 0], [m, 0, 0, 0], 1, s, Q, s)
        assert val > F(15401, 100000)
    w = F(3, 5)
    C = [F(8, 5), F(13, 20), F(4, 5)]
    v = support([10] + [-x * x for x in C], [7] + [2 * x for x in C], F(9, 2), w, w, w)
    assert v > F(1503, 1000)
    for a in (F(154, 1000), F(1, 5)):
        z = F(41, 10) + F(9, 2) * a - 1 - 12 * a
        assert z * z <= 64 * a * (1 - 4 * a)
    print("Two conductor-15 bounds and the chord verified.")


def canonical(N):
    return min(
        bytes(N[i][j][k] for i in p for j in p for k in p)
        for v in permutations(range(1, 6))
        for p in ((0, *v),)
    )


def identify(tables, path):
    print("Identification by complete tensors")
    rows = json.loads(path.read_text(encoding="utf-8"))
    matches = {canonical(r["N"]): r["id"] for r in rows}
    assert len(matches) == len(rows)
    seen = set()
    for ds, w, n, pair, X, N in tables:
        mu = max(a for row in N for t in row for a in t)
        if mu == 14:
            # The additional candidate, excluded by the third rotation.
            name = "fixed-involution obstruction"
            assert (ds, w, n, pair) == (
                (8, 16, 16),
                (1536, 512, 640, 256),
                2**17,
                (4, 4),
            )
            (y,) = [i for i, v in enumerate(X) if v[:4] == (32, 8, 16, 0)]
            (g,) = [i for i in range(1, 6) if X[i][:4] == ONE]
            assert N[g][y][y] == N[y][y][0] == 1 and N[y][y][y] == 2
            # sigma sends t to 3t - t^3. The first coordinate of a
            # field element is four times its trace, and adj = n / D.
            K = Field(ds)
            t = (0, 0, 8, 0)
            sigma = K.orbit(t).index(minus(scale(t, 3), K.mul(t, K.mul(t, t))))
            adj = K.adjugate(w)
            diff = minus(K.orbit(adj)[sigma], adj)
            assert K.mul(X[y][:4], diff)[0] == 8 * n  # nu_3(Y) = 2
        else:
            name = matches[canonical(N)]
        print(ds, w, "mu", mu, "->", name)
        seen.add(name)
    assert seen == {
        "2.127",
        "4.22",
        "4.91",
        "4.322",
        "4.629",
        "8.1660",
        "16.-",
        "fixed-involution obstruction",
    }


def main(path):
    counts = [Counter(), Counter()]
    spectra = list(ordinary_spectra(counts))
    c, hits = Counter(), []
    for D, pair in spectra:
        descent(D, pair, c, hits)
    assert len(spectra) == 69
    assert c == Counter(ratio=470, projection=8, other_embeddings=2)
    print("Descent", len(spectra), dict(c), "joint survivors", c["joint"])
    prefix = ((8, 12, 24), (4, 4), (60, -15, 2, -5))
    assert sorted(hits) == [
        prefix + ((60, -21, -10, 7), (1, F(49, 25))),
        prefix + ((60, -12, -16, 6), (1, F(36, 25))),
    ]
    for ds, pair, x, q, (u, v) in sorted(hits, reverse=True):
        print(ds, pair, "480x", x, "480q", q, "c P_R", u, "c |hat q|^2", v)
        assert F(x[3], 5) == -1 and F(q[3], 5) ** 2 == v
        assert u == 1 and v > (2 - u) ** 2
    survivors = []
    for D, pair in spectra:
        for fs, X, N in positive_tables(D, pair, counts[D.K.cyclic], H2):
            survivors.append((D.K.ds, D.w, D.n, fs, X, N))
    for kind, c in zip(("biquadratic", "cyclic"), counts):
        print(kind, dict(c))
    assert len(survivors) == 8
    large()
    identify(survivors, path)


if __name__ == "__main__":
    if len(sys.argv) > 1:
        file = Path(sys.argv[1])
    else:
        file = next(
            d / "rings.json"
            for d in Path(__file__).resolve().parents
            if (d / "rings.json").is_file()
        )
    main(file)
