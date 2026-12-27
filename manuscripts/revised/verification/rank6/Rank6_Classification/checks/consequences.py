"""Closed subsets, dimension comparisons and generator bounds in rank six."""

from collections import Counter, defaultdict
from itertools import combinations, permutations
from pathlib import Path

from catalog import SCALE, I, factors, floor_root, lattice, lookup

if not __debug__:
    raise RuntimeError("Run without -O")


def named(rows):
    return {r["id"] for r in rows}


def D(row):
    return row["dimension_floor_1e9"]


def data(rows):
    return len(rows), max(r["mu"] for r in rows), max(map(D, rows))


def dimfacts(rows, by):
    vals = {}
    simple = {}
    for row in rows:
        assert (
            vals.setdefault(D(row), row["dimension_polynomial"])
            == row["dimension_polynomial"]
        )
        for f, x in zip(row["simple_dimension_polynomials"], row["simple_floor_1e9"]):
            assert simple.setdefault(x, f) == f
            assert x == floor_root(tuple(f), SCALE)
            if x % SCALE == 0:
                assert len(f) == 2
    assert len(vals) == 44 and len(simple) == 76
    assert Counter(len(f) - 1 for f in vals.values()) == {
        1: 12,
        2: 21,
        3: 3,
        4: 6,
        6: 2,
    }
    assert sum(r["degree"] == 2 and r["self_dual"] == 6 for r in rows) == 16
    assert Counter(r["invertibles"] for r in rows) == {
        1: 13,
        2: 23,
        3: 2,
        4: 18,
        5: 3,
        6: 2,
    }
    assert {
        j: [
            sum(v["degree"] == k and v["self_dual"] == j for v in rows)
            for k in (1, 2, 3, 4, 6)
        ]
        for j in (2, 4, 6)
    } == {2: [3, 3, 0, 0, 0], 4: [8, 8, 0, 2, 0], 6: [10, 16, 4, 5, 2]}
    assert named(v for v in rows if v["self_dual"] == 2) == set(
        ["1.1", "1.6", "1.7", "1.11", "5.17", "40.-"]
    )
    assert data([v for v in rows if v["degree"] == 2 and v["self_dual"] == 6]) == (
        16,
        6,
        D(by["6.1764"]),
    )
    assert named(r for r in rows if r["dimension_polynomial"][-1] % 2) == set(
        [
            "1.11",
            "1.15",
            "2.143",
            "2.144",
            "5.17",
            "2.124",
            "2.140",
            "7.2274",
            "4.629",
            "1.34",
            "1.38",
        ]
    )
    assert data([r for r in rows if D(r) < D(by["4.155"])]) == (52, 7, D(by["2.143"]))
    assert named(v for v in rows if D(v) < D(by["4.155"]) and v["mu"] == 7) == {"7.572"}
    assert named(v for v in rows if D(v) > 215 * SCALE) == set(
        ["6.1764", "4.629", "8.1660", "16.-", "7.2274", "40.-"]
    )
    assert data([r for r in rows if r["mu"] <= 9]) == (59, 8, D(by["7.2274"]))
    assert data([r for r in rows if r["mu"] < 40]) == (60, 16, D(by["7.2274"]))
    assert data(rows) == (61, 40, D(by["40.-"]))
    assert named(r for r in rows if D(r) == D(by["7.2274"])) == {"7.2274"}
    assert by["7.2274"]["dimension_polynomial"] == [1, -585, 8450, -21125]
    # The formal codegrees agree with the eigenvalues of the Casimir
    # after removing the degree of each matrix block (the latter is
    # two only for the three noncommutative rings).
    three = set()
    for r in rows:
        p = factors(tuple(r["casimir_polynomial"]))
        if (1, -3) in p or (not r["commutative"] and p.count((1, -6)) >= 4):
            three.add(r["id"])
    print("Formal codegree three:", sorted(three))
    assert three == set(["1.14", "1.15", "2.144", "3.141", "3.47"])

    def is_integer(f):
        return len(f) == 2

    def square(f):
        return len(f) == 2 or len(f) == 3 and not f[1]

    squared = set()
    A = []
    B = []
    C = []
    for r in rows:
        f = r["simple_dimension_polynomials"]
        ints = [i for i in I if is_integer(f[i])]
        assert ints in r["subrings"]
        for a in f:
            if square(a):
                squared.add(a[1] ** 2 if len(a) == 2 else -a[2])
        if any(square(x) and x != [1, -1] for x in f):
            A.append(r)
        if len(ints) > r["invertibles"]:
            B.append(r)
            if any(len(s) == 4 for s in r["subrings"]):
                C.append(r)
    assert squared == {1, 2, 4, 5, 8, 9, 16, 25, 36, 49, 64}
    assert data(A) == (27, 8, D(by["8.1660"]))
    assert data(B) == (16, 7, D(by["3.47"]))
    assert data(C) == (12, 7, D(by["3.218"]))
    ranks = {
        r["id"]: sum(map(is_integer, r["simple_dimension_polynomials"])) for r in B
    }
    assert {a: b for a, b in ranks.items() if b < 6} == {
        "1.37": 3,
        "1.10": 4,
        "1.26": 4,
        "3.218": 4,
        "2.69": 5,
    }
    assert named(r for r in B if r["degree"] != 1) == {"1.37", "3.218"}
    print(
        "44 global and 76 simple dimensions. All rational-power and duality tests verified."
    )


def lat_class(v):
    return tuple(v["lattice_ranks"]), tuple(map(tuple, v["lattice_covers"]))


def posets(rows, by):
    types = defaultdict(list)
    plain = set()
    ranks = defaultdict(set)
    rules = defaultdict(list)
    doubles = []
    for r in rows:
        closed = [frozenset(s) for s in r["subrings"]]
        plain.add(lattice(closed, False))
        types[lat_class(r)].append(r["id"])
        n = r["N"]
        for s in r["subrings"]:
            if len(s) in (1, 6):
                continue
            ranks[len(s)].add(r["id"])
            w = min(
                bytes(n[i][j][k] for i in p for j in p for k in p)
                for t in permutations(s[1:])
                for p in [(0,) + t]
            )
            rules[w].append((r, s))
        if len(r["maximal_proper"]) > 1:
            doubles.append(r)
    assert len(types) == 19 and len(plain) == 14
    assert len(rules) == 15
    assert max(len(r["subrings"]) for r in rows) == 8
    assert named(r for r in rows if len(r["subrings"]) == 8) == {"1.20"}
    assert data(doubles) == (22, 4, D(by["4.322"]))
    assert [len(ranks[k]) for k in range(2, 6)] == [48, 27, 29, 6]
    # Compare every interior rank, cover, count and ring label with the paper.
    lines = (
        (Path(__file__).resolve().parents[1] / "lattices.tex").read_text().splitlines()
    )
    actual = [s for s in lines if s.startswith("$")]
    expected = []
    for (vertices, edges), keys in types.items():
        v = "".join(map(str, vertices)) or r"\varnothing"
        e = ",".join(f"{i}{j}" for i, j in edges) or r"\varnothing"
        rings = [k.replace(".", ",").replace("-", r"\text{--}") for k in keys]
        prefix = f"${v}$ & ${e}$ & {len(keys)} & "
        labels = next(s for s in actual if s.startswith(prefix))
        assert sorted(labels[len(prefix) : -2].split()) == sorted(
            f"$({x})$" for x in rings
        )
        assert labels.endswith(r"\\")
        expected.append(labels)
    assert sorted(actual) == sorted(expected)
    assert data([by[i] for i in ranks[3]]) == (27, 16, D(by["16.-"]))

    # Types are distinguished here by rank, number of self-duals and
    # largest simple dimension in this sample. The full tensors were
    # compared before using this convenient ordering.
    def key(rs):
        r, s = rs
        return (
            len(s),
            max(r["simple_floor_1e9"][i] for i in s),
            sum(r["dual"][i] == i for i in s),
        )

    counts = []
    for t in sorted(rules.values(), key=lambda t: key(t[0])):
        a, b, c = key(t[0])
        assert all(key(z) == (a, b, c) for z in t)
        S = named(r for r, s in t)
        counts.append((a, len(S), len(t)))
        if a == 3 and b == 2 * SCALE:
            assert data([by[i] for i in S]) == (6, 3, D(by["3.141"]))
    assert counts == [
        (2, 43, 69),
        (2, 8, 11),
        (3, 4, 4),
        (3, 8, 10),
        (3, 6, 9),
        (3, 2, 2),
        (3, 9, 11),
        (4, 6, 6),
        (4, 12, 12),
        (4, 3, 3),
        (4, 4, 4),
        (4, 2, 2),
        (4, 2, 2),
        (5, 3, 3),
        (5, 3, 3),
    ]
    print("19 ranked and 14 unranked lattices. 15 types of proper nontrivial subrings.")
    return types


def generating(rows, by):
    def generates(r, indices):
        return not any(set(indices) <= set(t) for t in r["maximal_proper"])

    assert Counter(len(r["generators"]) for r in rows) == {
        0: 4,
        1: 15,
        2: 23,
        3: 7,
        4: 3,
        5: 9,
    }
    assert named(r for r in rows if not r["generators"]) == set(
        ["1.3", "1.14", "1.20", "1.32"]
    )
    assert named(r for r in rows if len(r["generators"]) == 1) == set(
        [
            "1.4",
            "1.7",
            "1.21",
            "1.36",
            "1.37",
            "2.2",
            "2.53",
            "2.69",
            "2.71",
            "2.94",
            "2.127",
            "4.322",
            "5.17",
            "7.572",
            "40.-",
        ]
    )
    proper = set()
    special = []
    gap = []
    nonsd = []
    subset_count = Counter()
    for r in rows:
        f = r["simple_dimension_polynomials"]
        X = r["simple_floor_1e9"]
        H = r["generators"]
        assert H == [i for i in I if generates(r, [i])]
        irr = []
        for size in range(1, 6):
            for u in combinations(range(1, 6), size):
                if generates(r, u) and all(not generates(r, set(u) - {i}) for i in u):
                    irr.append(u)
                    subset_count[size] += 1
        assert all(len(u) <= 2 for u in irr)
        assert any(len(u) == 2 for u in irr) == (len(r["maximal_proper"]) > 1)
        for i, p in enumerate(f):
            if i not in H:
                proper.add(tuple(p))
                assert p == [1, -1] or r["dual"][i] == i
        if any(2732050807 < z <= 6 * SCALE for z in X):
            special.append(r)
        if any(1618033988 < z < 2 * SCALE for z in X):
            gap.append(r)
        if any(r["dual"][i] != i for i in H):
            nonsd.append(r)
    assert proper == {
        (1, -1),
        (1, 0, -2),
        (1, -1, -1),
        (1, -1, -2, 1),
        (1, -2),
        (1, -2, -1, 1),
        (1, -2, -1),
        (1, -3, 1),
        (1, -2, -2),
    }
    assert len(special) == 33 and named(gap) == set(
        ["1.23", "1.34", "1.38", "2.14", "2.75", "2.128"]
    )
    assert named(nonsd) == set(
        [
            "1.1",
            "1.6",
            "1.9",
            "1.10",
            "1.11",
            "2.14",
            "2.34",
            "2.36",
            "2.40",
            "2.49",
            "3.47",
            "4.22",
            "4.91",
            "4.155",
        ]
    )
    assert by["4.155"]["simple_dimension_polynomials"][1] == [1, -8, -2]
    assert (
        max(
            min(r["simple_floor_1e9"][i] for i in r["generators"] if r["dual"][i] != i)
            for r in nonsd
            if r["id"] != "4.155"
        )
        < 8242640687
    )
    assert subset_count == {1: 139, 2: 56}
    print("Irredundant generating subsets by size:", dict(sorted(subset_count.items())))

    a = {}
    b = {}
    for r in rows:
        k = r["id"]
        X = r["simple_floor_1e9"]
        a[k] = min((X[i] for i in r["generators"]), default=10**20)
        b[k] = max(min(X[i] for i in I if i not in v) for v in r["maximal_proper"])
    P = [
        (1, -1),
        (1, 0, -2),
        (1, -1, -1),
        (1, -1, -2, 1),
        (1, 0, -5, 0, 5),
        (1, -1, -5, 4, 6, -3, -1),
        (1, -2, -2),
        (1, -3, 0, 1),
        (1, -3),
        (1, -5, 4, 5),
        (1, -8, 2, 8, 1),
        (1, -40, -5),
    ]
    cuts = [floor_root(f, SCALE) for f in P]
    assert cuts == sorted(cuts)

    def changes(t):
        best = (0, 0)
        rec = {}
        for h in sorted(set(t.values()) - {10**20}):
            S = [by[k] for k, v in t.items() if v <= h]
            w = data(S)[1:]
            if w != best:
                rec[cuts.index(h)] = w
                best = w
        return rec

    def board(text):
        ans = {}
        for entry in text.split():
            z, m, k = entry.split("/")
            ans[int(z)] = (int(m), D(by[k]))
        return ans

    assert changes(a) == board(
        "0/1/1.6 1/1/1.1 2/1/1.11 3/1/1.23 4/2/2.128 5/2/1.34 7/2/2.124 8/3/3.47 9/7/7.2274 10/16/7.2274 11/40/40.-"
    )
    assert changes(b) == board(
        "0/1/1.6 1/1/1.1 2/2/2.34 5/2/1.34 6/4/4.322 7/4/2.124 8/4/3.47 9/7/7.2274 10/16/7.2274 11/40/40.-"
    )
    for t, c in (
        (a, [1, 13, 27, 39, 45, 50, 51, 53, 54]),
        (b, [2, 21, 37, 45, 50, 55, 55, 57, 58]),
    ):
        assert [sum(y <= x * SCALE for y in t.values()) for x in range(1, 10)] == c
    assert Counter(by[k]["mu"] for k, v in a.items() if v <= 6 * SCALE) == dict(
        enumerate([17, 22, 3, 4, 1, 2, 1], 1)
    )
    assert data(
        [r for r in rows if set(r["generators"]) & set(r["multiplicity_free"])]
    ) == (29, 3, 168 * SCALE)
    assert data([r for r in rows if generates(r, r["multiplicity_free"])]) == (
        33,
        3,
        168 * SCALE,
    )
    simple = sorted(
        (r for r in rows if len(r["subrings"]) == 2), key=lambda r: a[r["id"]]
    )
    assert [r["id"] for r in simple] == [
        "1.34",
        "2.124",
        "2.140",
        "3.47",
        "7.2274",
        "6.1764",
        "2.144",
        "2.143",
        "4.629",
    ]
    low = [min(r["simple_floor_1e9"][1:]) for r in simple]
    assert [(x + 500000) // 1000000 for x in low] == [
        1942,
        2879,
        2879,
        3000,
        3377,
        3562,
        3791,
        4193,
        4574,
    ]
    assert [sum(x <= t * SCALE for x in low) for t in range(3, 7)] == [4, 7, 9, 9]
    assert min(by["4.629"]["simple_floor_1e9"][1:]) == floor_root(
        (1, -5, 0, 10, -5), SCALE
    )
    print("All dimension thresholds for single and joint generation verified.")


def profiles(rows, by):
    from math import isqrt

    from catalog import characteristic

    def field(v):
        _, b, c = v["dimension_polynomial"]
        t = b * b - 4 * c
        a = next(i for i in range(2, 100) if isqrt(t // i) ** 2 * i == t)
        return a if a % 4 == 1 else 4 * a

    def spec(r):
        y = list(factors(tuple(r["casimir_polynomial"])))
        if not r["commutative"]:
            f = {"1.14": 3, "1.15": 3, "2.34": 4}[r["id"]]
            for _ in range(4):
                y.remove((1, -2 * f))
            y.append((1, -f))
        return y

    quad = [v for v in rows if v["degree"] == 2]
    groups = defaultdict(set)
    for v in quad:
        c = field(v)
        S = spec(v)
        l = sum(len(f) == 3 for f in S)
        groups[c, l].add(v["id"])
        if l == 2:
            assert [a for a in S if len(a) == 2] == [(1, -5 if c == 5 else -4)] * 2
    expected = {
        (5, 1): "2.34 2.98 5.17 40.-",
        (5, 2): "2.128 3.218 6.1712",
        (5, 3): "1.11 1.36 1.37",
        (8, 1): "4.155",
        (8, 2): "2.94",
        (12, 1): "1.24 2.40 2.97 4.249",
        (12, 2): "2.2 2.14 2.53 2.75 6.345",
        (13, 1): "1.15",
        (17, 1): "6.1764",
        (21, 1): "2.144",
        (24, 1): "2.4 2.49",
        (29, 1): "2.143",
    }
    assert groups == {k: set(v.split()) for k, v in expected.items()}
    assert len([r for r in quad if (1, -4) not in spec(r)]) == 11
    for omitted in ((5,), (5, 8)):
        assert data([r for r in quad if field(r) not in omitted])[1:] == (
            6,
            D(by["6.1764"]),
        )
    for r in rows:
        if r["degree"] == 4:
            a = spec(r)
            a.remove(tuple(r["dimension_polynomial"]))
            if r["id"] == "2.127":
                assert a == [(1, -10, 20)]
            else:
                assert len(a) == 2 and a[0] == a[1] and len(a[0]) == 2
    assert spec(by["1.23"]) == [tuple(by["1.23"]["dimension_polynomial"])] * 2
    for k, other in {
        "2.124": [(1, 0, -3, 1)],
        "2.140": [(1, 1), (1, 1), (1, -2)],
        "7.2274": [(1, 1), (1, 0), (1, -1)],
    }.items():
        r = by[k]
        d = r["simple_floor_1e9"]
        assert spec(r).count((1, -5 if k == "7.2274" else -9)) == 3
        for i in I:
            if d[i] != min(d[1:]):
                continue
            f = list(factors(characteristic(r["N"][i])))
            f.remove(tuple(r["simple_dimension_polynomials"][i]))
            assert sorted(f) == sorted(other)
    assert named(
        r for r in rows if [1, -3, 0, 1] in r["simple_dimension_polynomials"]
    ) == {"2.124", "2.140"}
    for k, w in (("2.124", [0, 0, 0, 1, 1, 2]), ("2.140", [1, 1, 1, 1, 1, 2])):
        n = by[k]["N"]
        assert sorted(n[i][i][i] for i in I) == w
    graded = [r for r in rows if r["degree"] != 1 and r["adjoint_rank"] < 6]
    assert len(graded) == 9 and all(r["commutative"] for r in graded)
    assert (
        len(
            [
                r
                for r in rows
                if r["degree"] != 1 and r["adjoint_rank"] == 6 and r["commutative"]
            ]
        )
        == 29
    )
    for a, keys in ((4, "1.6 1.20 1.21 1.23 2.53"), (20, "1.11 1.36 1.37 1.38 2.127")):
        assert [by[k]["M26"] for k in keys.split()] == [
            a * j for j in (3, 22, 71, 170, 422)
        ]
    print(
        "Codegree profiles, cubic characters, triality and tensor product identifiers verified."
    )


def parity(rows, by):
    def poly(v):
        return tuple(c % 2 for c in v["dimension_polynomial"])

    def remainder(a, b):
        while a.bit_length() >= b.bit_length():
            a ^= b << (a.bit_length() - b.bit_length())
        return a

    odd = {r["id"]: abs(r["dimension_polynomial"][-1]) for r in rows if poly(r)[-1]}
    assert odd == {
        "1.11": 45,
        "1.15": 117,
        "2.143": 725,
        "2.144": 441,
        "5.17": 225,
        "2.124": 729,
        "2.140": 729,
        "7.2274": 21125,
        "4.629": 50625,
        "1.34": 13**5,
        "1.38": 5**3 * 7**4,
    }
    f = {int("".join(map(str, poly(by[k]))), 2) for k in odd}
    assert f == {0b111, 0b1101, 0b10011, 0b1100111, 0b1010111}
    for a in f:
        assert all(
            remainder(a, b) for b in range(2, 1 << ((a.bit_length() - 1) // 2 + 1))
        )
    assert data([by[k] for k in odd]) == (11, 7, D(by["7.2274"]))
    assert data([by[k] for k in odd if by[k]["degree"] == 2]) == (5, 5, D(by["2.143"]))
    assert data([r for r in rows if D(r) <= 215 * SCALE]) == (55, 7, D(by["6.345"]))
    assert data([r for r in rows if D(r) <= 303 * SCALE]) == (56, 7, D(by["6.1764"]))
    assert [v["id"] for v in sorted(rows, key=D) if D(v) > 215 * SCALE][:2] == [
        "6.1764",
        "4.629",
    ]
    print("All eleven odd norms and dyadic irreducibilities verified.")


def level_five_and_ising(rows):
    from itertools import permutations

    from catalog import IDENTITY as basis
    from catalog import UNIT, I

    def e(*labels):
        return tuple(labels.count(j) for j in I)

    level = set()
    ising = defaultdict(set)
    for r in rows:
        n = [[tuple(y) for y in m] for m in r["N"]]
        k = r["id"]
        for a, b in permutations(range(1, 6), 2):
            if n[a][a] == e(0, b) and n[a][b] == e(a, b) and n[b][b] == e(0, a, b):
                level.add(k)
            if not (n[a][a] == UNIT and n[b][b] == e(0, a) and n[a][b] == basis[b]):
                continue
            for x in I:
                if x in (0, a, b):
                    continue
                gx = n[a][x].index(1)
                if x == gx:
                    continue
                sx = basis.index(n[b][x])
                assert len({0, a, b, x, gx, sx}) == 6
                u = n[x][x]
                assert u[0] + u[a] == 1 and not u[b]
                ising[k].add((u[a], max(u[x], u[gx]), min(u[x], u[gx]), u[sx]))
    assert level == {"1.23", "1.38"}
    assert dict(ising) == {
        "1.3": {(1, 0, 0, 0)},
        "1.20": {(0, 0, 0, 0)},
        "1.36": {(0, 1, 0, 0)},
        "2.14": {(1, 0, 0, 1)},
        "2.75": {(0, 0, 0, 1)},
        "2.94": {(0, 1, 1, 0)},
        "4.91": {(1, 1, 1, 2)},
        "8.1660": {(0, 3, 3, 4)},
    }
    print(
        "All adjoint level-five and Ising embeddings and extension parameters verified."
    )


def run(rows):
    by = {v["id"]: v for v in rows}
    dimfacts(rows, by)
    posets(rows, by)
    generating(rows, by)
    profiles(rows, by)
    parity(rows, by)
    level_five_and_ising(rows)


if __name__ == "__main__":
    run(lookup())
