"""Necessary ribbon tests on the 58 commutative rank-six tables."""

from fractions import Fraction as Q
from itertools import combinations_with_replacement, product
from math import isqrt, lcm, prod

from catalog import IDENTITY, PAIRS, I, characteristic, lookup

if not __debug__:
    raise RuntimeError("Run without -O.")


def vafa(r):
    """Triangular basis of the integral lattice of twist relations."""
    n = r["N"]
    z = r["dual"]
    rows = []
    for i in range(1, 6):
        if i > z[i]:
            row = [0] * 5
            row[i - 1] = 1
            row[z[i] - 1] = -1
            rows.append(row)
    for i, j, k, h in combinations_with_replacement(range(1, 6), 4):
        p = [
            [n[i][a][x] * n[b][c][z[x]] for x in I]
            for a, b, c in ((j, k, h), (k, j, h), (h, k, j))
        ]
        u = sum(p[0])
        assert all(u == sum(a) for a in p)
        if u:
            rows.append(
                [
                    u * (i, j, k, h).count(x) - sum(p[a][x] for a in range(3))
                    for x in range(1, 6)
                ]
            )
    t = []
    for j in range(5):
        while True:
            a = min((r for r in rows if r[j]), key=lambda r: abs(r[j]))
            if a[j] < 0:
                a[:] = [-x for x in a]
            rows.remove(a)
            rows = [
                [x - y * (r[j] // a[j]) for x, y in zip(r, a)] if r[j] else r
                for r in rows
            ]
            if all(r[j] == 0 for r in rows):
                t.append(a)
                break
            rows.append(a)
    return t


def solutions(T):
    """Back-substitute in Q/Z, yielding each vector once."""
    if not T:
        yield [Q(0)] * 6
        return
    i = 5 - len(T)
    for v in solutions(T[1:]):
        x = sum((v[k + 1] * T[0][k] for k in range(i + 1, 5)), Q(0)) % 1
        for j in range(T[0][i]):
            v[i + 1] = ((j - x) / T[0][i]) % 1
            yield v


def powers(n, a):
    mat = [[sum(n[x][i][j] * a[x] for x in I) for j in I] for i in I]
    v = IDENTITY[0]
    for _ in range(7):
        yield v
        v = [sum(v[i] * mat[i][j] for i in I) for j in I]


def reduce_rows(mat, p):
    x = [[a % p for a in r] + list(y) for r, y in zip(mat, IDENTITY)]
    for i in I:
        k = next((j for j in range(i, 6) if x[j][i]), None)
        if k is None:
            return None
        x[i], x[k] = x[k], x[i]
        a = pow(x[i][i], -1, p)
        x[i] = [a * t % p for t in x[i]]
        for k in I:
            if k != i:
                x[k] = [(b - x[k][i] * c) % p for b, c in zip(x[k], x[i])]
    return [row[6:] for row in x]


def all_rows(n, p, v):
    inv = reduce_rows(v, p)
    if inv is None:
        return None
    # Express x**6 in 1,x,...,x**5
    a0, a1, a2, a3, a4, a5 = [-sum(v[-1][j] * inv[j][i] for j in I) % p for i in I]
    yy = [
        z
        for z in range(p)
        if (((((z + a5) * z + a4) * z + a3) * z + a2) * z + a1) * z % p == (-a0) % p
    ]
    if len(yy) != 6:
        return None
    chars = {tuple(sum(r[i] * pow(z, i, p) for i in I) % p for r in inv) for z in yy}
    assert len(chars) == 6
    for d in chars:
        assert d[0] == 1
        assert all(
            (d[i] * d[j] - sum(a * b for a, b in zip(n[i][j], d))) % p == 0
            for i, j in PAIRS
        )
    assert reduce_rows(sorted(chars), p)
    return chars


def usable(n, p):
    # The last nonzero coefficient of each characteristic polynomial must
    # stay nonzero modulo p. Nonzero character values then stay nonzero too.
    return all(next(t for t in reversed(characteristic(m)) if t) % p for m in n)


def prime(p):
    return p > 1 and all(p % i for i in range(2, isqrt(p) + 1))


def primitive(p, m):
    # primitive m-th root of unity
    assert (p - 1) % m == 0
    factors = [a for a in range(2, m + 1) if m % a == 0 and prime(a)]
    for t in range(2, p):
        z = pow(t, (p - 1) // m, p)
        if all(pow(z, m // a, p) != 1 for a in factors):
            return z
    raise ArithmeticError


def split(n, m):
    v = list(powers(n, (0, 1, 2, 4, 7, 9)))
    for p in range(1, 20000, 2 * m):
        if p < 10000 or not prime(p):
            continue
        ch = all_rows(n, p, v)
        if ch and usable(n, p):
            return p, primitive(p, 2 * m), ch
    raise ArithmeticError


def monodromy(n, p, d, t, ch):
    w = [a * b % p for a, b in zip(t, d)]
    it = [pow(x, -1, p) for x in t]
    for i in I:
        inv = it[i] * pow(d[i], -1, p) % p
        h = tuple(
            sum(x * y for x, y in zip(w, N)) * inv * it[j] % p
            for j, N in enumerate(n[i])
        )
        if h not in ch:
            return False
    return True


def crossing(n, p, d, t, s):
    w = [a * b % p for a, b in zip(s, d)]
    for i in I:
        a = [(e, w[k]) for k, e in enumerate(n[i][i]) if e]
        h = d[i] * t[i] * t[i] % p
        if not any(
            sum(v) % p == h
            for v in product(*([c * y for c in range(-x, x + 1, 2)] for x, y in a))
        ):
            return False
    return True


def check(r):
    n = r["N"]
    v = vafa(r)
    tw = list(map(tuple, solutions(v)))
    assert len(set(tw)) == len(tw) == prod(v[i][i] for i in range(5))
    m = lcm(*(x.denominator for v in tw for x in v))
    p, z, ch = split(n, m)
    dlist = [d for d in ch if all(d) and all(d[i] == d[r["dual"][i]] for i in I)]
    out = [0, 0, 0, 0]
    types = set()
    for x in tw:
        s = [pow(z, int(m * y), p) for y in x]
        t = [(a * a) % p for a in s]
        dd = [d for d in dlist if monodromy(n, p, d, t, ch)]
        if dd:
            out[0] += 1
            ee = [d for d in dd if crossing(n, p, d, t, s)]
            if not ee:
                continue
            out[1] += 1
            B = tuple(
                i
                for i in I
                if all((t[i] * t[j] - t[k]) % p == 0 for j, k in PAIRS if n[i][j][k])
            )
            out[2] += int(len(B) < 6)
            out[3] += int(len(B) == 1)
            if r["id"] in BRAIDED:
                assert list(B) in r["subrings"]
                for d in ee:
                    name = transparent(r, B, t, d, p)
                    if name is not None:
                        types.add(name)
    return len(tw), m, p, *out, types


def transparent(r, B, t, e, p):
    """Necessary parity on the symmetric subring via the trace of a crossing."""
    f = r["simple_dimension_polynomials"]
    if any(len(f[i]) != 2 for i in B):
        return None
    super_case = False
    for i in B:
        a = e[i] * t[i] % p
        d = -f[i][1]
        if a == d:
            continue
        if a != p - d:
            return None
        super_case = True
    if len(B) == 6:
        name = "all"
    elif len(B) == 3 and any(f[i] == [1, -2] for i in B):
        assert sorted(-f[i][1] for i in B) == [1, 1, 2]
        name = "S3"
    else:
        assert all(f[i] == [1, -1] for i in B)
        name = "V" if len(B) == 4 and all(i == r["dual"][i] for i in B) else str(len(B))
    return name + ("-" if super_case else "")


def check_centers(data):
    # A minus suffix denotes nontrivial super parity.
    types = {
        "1.6": "1 2 2- 3 all all-",
        "1.11": "1 3",
        "1.20 1.23": "1 2 2-",
        "1.26 1.34 1.36 1.38 2.124 2.140 2.144": "1",
        "1.4": "2 S3 4 4- all all-",
        "1.21": "2 S3 V V- all all-",
        "1.9": "2",
        "1.24": "2 2-",  # The free involution excludes the Tannakian C2 by the rank-three theorem.
        "1.30 1.32": "2 S3 all",
        "1.37": "2 S3",
        "2.11": "4 all",
        "3.47 7.572": "all",
    }
    expected = {i: set(v.split()) for keys, v in types.items() for i in keys.split()}
    assert set(expected) == BRAIDED
    assert all(data[i][7] == v for i, v in expected.items())
    r = next(r for r in lookup() if r["id"] == "1.24")
    assert r["nonunit_fixes"] == [0] and r["dimension_polynomial"] == [1, -48, 144]
    expected["1.24"].remove("2")
    assert sum("all" in v for v in expected.values()) == 8
    assert sum(any(a.rstrip("-") != "all" for a in v) for v in expected.values()) == 19
    assert sum("1" in v for v in expected.values()) == 11
    assert sum(len(v) for v in expected.values()) == 47
    assert sum(len({a.rstrip("-") for a in v}) for v in expected.values()) == 39
    print("Transparent subrings and super parity verified on all 21 rings.")


MODULAR = {
    "1.6",
    "1.11",
    "1.20",
    "1.23",
    "1.26",
    "1.34",
    "1.36",
    "1.38",
    "2.124",
    "2.140",
    "2.144",
}
OTHER = {"1.4", "1.9", "1.21", "1.24", "1.30", "1.32", "1.37", "2.11"}
ONLY_SYMMETRIC = {"2.71", "2.105", "3.47", "3.141", "4.249", "6.1764", "7.572"}
BRAIDED = MODULAR | OTHER | {"3.47", "7.572"}


def main():
    data = {r["id"]: check(r) for r in lookup() if r["commutative"]}
    assert len(data) == 58 and max(v[0] for v in data.values()) == 1620
    check_centers(data)
    assert max(v[2] for v in data.values()) <= 20000
    totals = [sum(v[j] for v in data.values()) for j in (0, 3, 4, 5, 6)]
    assert totals == [5725, 567, 325, 307, 164]
    assert {k for k, x in data.items() if x[6]} == MODULAR
    assert {k for k, x in data.items() if x[5] and not x[6]} == OTHER
    assert {k for k, x in data.items() if x[4] and not x[5]} == ONLY_SYMMETRIC
    assert max(r["mu"] for r in lookup() if r["id"] in BRAIDED) == 7
    assert (
        max(r["dimension_floor_1e9"] for r in lookup() if r["id"] in BRAIDED)
        == 168 * 10**9
    )
    print("Ribbon tests on 58 rings. Numbers of twist vectors:", totals)
    print(
        "Survivors:",
        len(MODULAR),
        "modular,",
        len(OTHER),
        "further nonsymmetric,",
        len(ONLY_SYMMETRIC),
        "symmetric only.",
    )


if __name__ == "__main__":
    main()
