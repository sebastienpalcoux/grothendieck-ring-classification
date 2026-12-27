"""Independent rank-six table and dimension checks. Standard library only.

All polynomials have descending coefficients. The eigenvalue calculations
use symmetric integer matrices and rational isolating intervals. No factor
or root from the catalogue is taken on trust.
"""

import json
from collections import Counter
from functools import cache
from hashlib import sha256
from itertools import permutations, product
from math import comb, isqrt, prod
from pathlib import Path

if not __debug__:
    raise RuntimeError("Run without -O. The checks use assertions.")

ROOT = Path(__file__).resolve().parents[1]
I = range(6)
PAIRS = tuple(product(I, repeat=2))
TRIPLES = tuple(product(I, repeat=3))
ORDER = tuple((0,) + p for p in permutations(range(1, 6)))
SCALE = 10**9
UNIT = (1, 0, 0, 0, 0, 0)
IDENTITY = tuple(tuple(int(i == j) for j in I) for i in I)


def matmul(x, y):
    cols = tuple(zip(*y))
    return tuple(
        tuple(sum(a * b for a, b in zip(row, col)) for col in cols) for row in x
    )


def check_ring(n):
    assert len(n) == 6 and all(len(m) == len(row) == 6 for m in n for row in m)
    assert all(isinstance(n[i][j][k], int) and n[i][j][k] >= 0 for i, j, k in TRIPLES)
    assert n[0] == IDENTITY and tuple(m[0] for m in n) == IDENTITY
    assert all(sum(row[0] for row in m) == 1 for m in n)
    dual = tuple(next(j for j in I if n[i][j][0]) for i in I)
    assert all(dual[dual[i]] == i for i in I)
    for i, j, k in TRIPLES:
        assert n[i][j][k] == n[dual[j]][dual[i]][dual[k]] == n[dual[i]][k][j]
    for i, j in PAIRS:
        p = matmul(n[i], n[j])
        # Matrices here act on rows on the right, so the product is reversed.
        for a, b in PAIRS:
            assert p[a][b] == sum(n[j][i][k] * n[k][a][b] for k in I)
    return dual


def characteristic(m):
    """Newton identities for an integral 6 x 6 matrix."""
    a = IDENTITY
    c = [1]
    tr = []
    for k in range(1, 7):
        a = matmul(a, m)
        tr.append(sum(a[i][i] for i in I))
        q, r = divmod(-sum(x * y for x, y in zip(c, reversed(tr))), k)
        assert not r
        c.append(q)
    return tuple(c)


def ev(f, x):
    a = 0
    for c in f:
        a = a * x + c
    return a


def divide(f, g):
    assert g[0] == 1
    r = list(f)
    out = []
    for j in range(1 + len(f) - len(g)):
        c = r[j]
        out.append(c)
        for k, v in enumerate(g):
            r[j + k] -= c * v
    return None if any(r) else tuple(out)


@cache
def signed_divisors(x):
    assert x > 0
    d = sorted({k for i in range(1, isqrt(x) + 1) if x % i == 0 for k in (i, x // i)})
    return tuple(d + [-a for a in d])


@cache
def factors(f):
    """Kronecker factorization, with the leading coefficient already known.

    A monic integral factor g of degree r divides f at any r consecutive
    integer points. Interpolate g(x)-x^r (degree < r). Here r<=3.
    """
    d = len(f) - 1
    if d <= 1:
        return (f,)
    samples = {i: ev(f, i) for i in range(-4, 5)}
    for i, c in samples.items():
        if c == 0:
            g = (1, -i)
            return (g,) + factors(divide(f, g))
    values = {i: signed_divisors(abs(c)) for i, c in samples.items()}
    for r in range(1, d // 2 + 1):
        j = min(
            range(-4, 6 - r),
            key=lambda t: prod(len(values[x]) for x in range(t, t + r)),
        )
        points = range(j, j + r)
        for w in product(*(values[x] for x in points)):
            b = [v - x**r for v, x in zip(w, points)]
            if r == 1:
                g = (1, b[0])
            if r == 2:
                a = b[1] - b[0]
                g = (1, a, b[0] - a * j)
            if r == 3:
                a, rem = divmod(b[2] - 2 * b[1] + b[0], 2)
                if rem:
                    continue
                t = b[1] - b[0] - a * (2 * j + 1)
                g = (1, a, t, b[0] - j * (t + a * j))
            h = divide(f, g)
            if h is not None:
                return factors(g) + factors(h)
    return (f,)


def translate(f, x, b):
    """Coefficients of b^d f((t+x)/b), in ascending order."""
    a = f[::-1]
    return [
        sum(
            a[i] * comb(i, j) * x ** (i - j) * b ** (len(a) - 1 - i)
            for i in range(j, len(a))
        )
        for j in range(len(a))
    ]


@cache
def floor_root(f, b):
    # The factors are totally real. All translated coefficients are
    # nonnegative just at and to the right of the largest root.
    lo, hi = 0, b
    assert min(translate(f, 0, b)) < 0
    while min(translate(f, hi, b)) < 0:
        hi *= 2
    while hi > lo + 1:
        x = (hi + lo) // 2
        if min(translate(f, x, b)) < 0:
            lo = x
        else:
            hi = x
    return hi if translate(f, hi, b)[0] == 0 else lo


@cache
def largest(c, scale=1):
    # There is a positive root. Keep only irreducibles with a positive root.
    polys = set(g for g in factors(c) if min(g) < 0)
    vals = [(floor_root(g, SCALE), g) for g in polys]
    h = max(vals)[0]
    assert sum(v == h for v, _ in vals) == 1
    g = max(vals)[1]
    # Convert from scale*d_X to d_X.
    f = tuple(a // scale**i for i, a in enumerate(g))
    assert all(v * scale**i == a for i, (a, v) in enumerate(zip(g, f)))
    return f, h // scale


def dimension_data(n):
    cap = tuple(
        tuple(sum(m[i][k] * m[j][k] for m in n for k in I) for j in I) for i in I
    )
    char = characteristic(cap)
    D, h = largest(char)
    dims = []
    for m in n:
        s = tuple(tuple(m[i][j] + m[j][i] for j in I) for i in I)
        dims.append(largest(characteristic(s), 2))
    lo = sum(x * x for _, x in dims)
    hi = sum((x + 1) ** 2 for _, x in dims)
    assert lo <= (h + 1) * SCALE and hi >= h * SCALE
    return char, D, h, tuple(dims)


def mul(n, u, v):
    return tuple(
        sum(u[i] * v[j] * n[i][j][k] for i, j in PAIRS if u[i] and v[j]) for k in I
    )


def moments(n):
    w = [[0] * 6 for _ in range(9)]
    for y in IDENTITY:
        x = UNIT
        for j in range(1, 9):
            x = mul(n, x, y)
            for i in I:
                w[j][i] += x[i]
    return w


def parts(s, m=1):
    if not s:
        yield ()
    for t in range(m, s + 1):
        for a in parts(s - t, t):
            yield (t,) + a


def moment(n, w, a):
    v = UNIT
    for j in a:
        v = mul(n, v, w[j])
    return v[0]


def subrings(n, dual):
    for mask in range(1, 64, 2):
        v = frozenset(i for i in I if mask >> i & 1)
        if any(dual[i] not in v for i in v):
            continue
        if all(not n[i][j][k] or k in v for i in v for j in v for k in I):
            yield v


def generated(closed, seed):
    seed = frozenset(seed)
    return frozenset.intersection(*(v for v in closed if seed <= v))


def lattice(closed, labels=True):
    v = [s for s in closed if 1 < len(s) < 6]

    def seq(p):
        r = tuple(map(len, p)) if labels else (len(p),)
        edges = tuple(
            (i + 1, j + 1)
            for i, u in enumerate(p)
            for j, t in enumerate(p)
            if u < t and not any(u < a < t for a in p)
        )
        return r, edges

    return min(map(seq, permutations(v)))


def canonical(n):
    return min(bytes(n[i][j][k] for i in p for j in p for k in p) for p in ORDER)


def analyze(key, n):
    n = tuple(tuple(map(tuple, m)) for m in n)
    dual = check_ring(n)
    char, D, h, dims = dimension_data(n)
    g = [i for i in I if n[i][dual[i]] == UNIT]
    assert g == [i for i in I if dims[i][0] == (1, -1)]
    closed = sorted(subrings(n, dual), key=lambda v: (len(v), sorted(v)))
    ad = generated(closed, (k for i in I for k in I if n[i][dual[i]][k]))
    maximal = [
        a
        for a in closed
        if len(a) < 6 and not any(a < b and len(b) < 6 for b in closed)
    ]
    gens = [i for i in I if len(generated(closed, [i])) == 6]
    free = [i for i in I if max(map(max, n[i])) == 1]
    mu = max(n[i][j][k] for i, j, k in TRIPLES)
    assert int(key.split(".")[0]) == mu
    w = moments(n)
    p, q = lattice(closed)
    assert h % 10**7 != 5 * 10**6 or len(D) == 2
    return dict(
        id=key,
        mu=mu,
        degree=len(D) - 1,
        dimension_polynomial=D,
        dimension_floor_1e9=h,
        casimir_polynomial=char,
        simple_dimension_polynomials=[p for p, x in dims],
        simple_floor_1e9=[x for p, x in dims],
        dual=dual,
        invertibles=len(g),
        invertible_indices=g,
        adjoint_rank=len(ad),
        adjoint=sorted(ad),
        self_dual=sum(i == dual[i] for i in I),
        commutative=all(n[i][j] == n[j][i] for i, j in PAIRS),
        has_fibonacci=any(
            sum(n[i][i]) == 2 and n[i][i][i] == n[i][i][0] == 1 for i in I
        ),
        nonunit_fixes=sorted(sum(n[i][j][j] for j in I) for i in g[1:]),
        end_W_squared=sum(a * a for a in mul(n, w[1], w[1])),
        M26=moment(n, w, (2, 6)),
        lattice_ranks=p,
        lattice_covers=q,
        subrings=[sorted(v) for v in closed],
        maximal_proper=[sorted(v) for v in maximal],
        generators=gens,
        multiplicity_free=free,
        canonical_sha256=sha256(canonical(n)).hexdigest(),
        N=n,
    )


def lookup():
    return json.loads((ROOT / "rings.json").read_text())


def printed():
    for x in (ROOT / "modeltable.tex").read_text().splitlines():
        if not x.startswith("$(") or not x[2].isdigit():
            continue
        label, d, m, model, source = x[:-2].split(" & ")
        key = label[2:-2].replace(",", ".").replace(r"\text{--}", "-")
        yield key, (d.strip("$"), int(m.strip("$")), model[1:-1], source)


LABELS = "1ABCXY"


def linear_combination(v):
    return (
        "+".join(("" if n == 1 else str(n)) + a for n, a in zip(v, LABELS) if n) or "0"
    )


def check_products(rows, table):
    """Compare the 1525 printed cells and all 61 labels to Table 1."""
    lines = (ROOT / "products.tex").read_text().splitlines()
    body = [x for x in lines if x.startswith((r"\ring{", r"\products{"))]
    by = {v["id"]: v for v in rows}
    assert len(body) == 6 * len(table)
    for a, (key, (d, m, model, _)) in enumerate(table):
        r = by[key]
        cap = body[6 * a]
        sid = "(" + key.replace(".", ",").replace("-", "--") + ")"
        sign = "" if r["commutative"] else r"$^{\dagger}$"
        where = ("=" if r["degree"] == 1 else r"\approx ") + d
        if key == "8.1660":
            model = r"\text{Ising extension}"
        if key == "16.-":
            model = r"\text{Half-}E_6\text{ extension}"
        assert cap == r"\ring{" + "}{".join([sid, sign, model, where, str(m)]) + "}", (
            cap
        )
        for i in range(1, 6):
            entries = [linear_combination(v) for v in r["N"][i][1:]]
            assert (
                body[6 * a + i]
                == r"\products{" + LABELS[i] + "}{" + "}{".join(entries) + "}"
            )
    print("All 1,525 nonunit products match the printed supplement.")


def verify(rows):
    assert (
        len(rows) == len({v["id"] for v in rows}) == len({v["M26"] for v in rows}) == 61
    )
    assert len({canonical(v["N"]) for v in rows}) == 61
    assert Counter(v["degree"] for v in rows) == {1: 21, 2: 27, 3: 4, 4: 7, 6: 2}
    assert Counter(v["mu"] for v in rows) == {
        1: 21,
        2: 22,
        3: 3,
        4: 6,
        5: 1,
        6: 3,
        7: 2,
        8: 1,
        16: 1,
        40: 1,
    }
    assert sorted(v["id"] for v in rows if not v["commutative"]) == [
        "1.14",
        "1.15",
        "2.34",
    ]
    table = list(printed())
    assert len(table) == 61 and len(dict(table)) == 61
    assert set(dict(table)) == {v["id"] for v in rows}
    for v in rows:
        key = v["id"]
        fresh = analyze(key, v["N"])
        clean = json.loads(json.dumps(fresh))
        assert all(v[a] == val for a, val in clean.items()), key
        dim, m, model, source = dict(table)[key]
        h = v["dimension_floor_1e9"]
        if v["degree"] == 1:
            assert str(h // SCALE) == dim
        else:
            q = (h + SCALE // 200) // (SCALE // 100)
            assert dim == f"{q // 100}.{q % 100:02d}", (key, dim, q)
        assert (
            v["M26"] == m and v["model_tex"] == model and v["reference_tex"] == source
        )
    print(
        "All 61 based rings, dimension polynomials, 7,320 orderings and Table 1 verified."
    )
    check_products(rows, table)
    short = {}
    powers = [(v["N"], moments(v["N"])) for v in rows if v["commutative"]]
    for weight in range(1, 9):
        for a in parts(weight):
            short[a] = len({moment(n, w, a) for n, w in powers})
    assert max(x for a, x in short.items() if sum(a) < 8) == 54
    assert [a for a, x in short.items() if x == 58] == [(2, 6)]
    print("M_2,6 is injective. It has least total degree among single power-sum tests.")


if __name__ == "__main__":
    verify(lookup())
