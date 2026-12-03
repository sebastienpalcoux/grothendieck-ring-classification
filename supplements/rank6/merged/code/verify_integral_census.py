"""Verify the table inspections in the integral-rank-six classification.

Python 3, standard library. Run without options to check all 58 candidates.
Use --entry 15 (repeatable) to print the exact subrings, sign actions and
quotient dimensions for an individual printed entry. Use --all to print every
entry, or --compare-source FILE to compare tensors with the ancillary data
after conversion to JSON. Existence and nonexistence use the manuscript.
"""
import argparse
import json
from fractions import Fraction
from itertools import combinations, permutations, product
from math import isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
BASIS = tuple(range(6))
FULL = frozenset(BASIS)
REALIZED = {1, 2, 3, 4, 5, 7, 8, 9, 14, 16, 18, 20, 30}
SWAPS = {15: 16, 16: 15, 22: 23, 23: 22}

# These are the types of the specified first k simples, not merely subsets
# of the dimension multiset. The test below checks dual/product closure.
FORBIDDEN_INITIAL_TYPE = {
    (31, 41, 46): (1, 1, 1, 3, 6),
    (42, 43, 47, 57, 58): (1, 1, 2, 6),
    (45,): (1, 1, 2, 2, 5),
    (49, 54, 56): (1, 1, 2, 3),
    (50,): (1, 1, 5, 7, 8),
    (51,): (1, 1, 2, 6, 6),
    (52, 55): (1, 1, 1, 3, 12),
    (53,): (1, 1, 2, 2, 10),
}


def require(condition, entry, fact):
    if not condition:
        raise ValueError(f"Printed entry {entry}: {fact}")


def unit_vector(k, size=6):
    return [int(i == k) for i in range(size)]


def supports(n):
    return [[frozenset(k for k, a in enumerate(col) if a) for col in row] for row in n]


def based_subrings(support, dual):
    subrings = []
    for size in range(6):
        for nonunits in combinations(BASIS[1:], size):
            s = frozenset((0,) + nonunits)
            if all(dual[i] in s for i in s) and all(support[i][j] <= s for i in s for j in s):
                subrings.append(s)
    return subrings


def matrix_product(x, y):
    return [[sum(x[i][a]*y[a][j] for a in BASIS) for j in BASIS] for i in BASIS]


def check_tables(r):
    n, d, dual, fs = r["N"], r["fp_dimensions"], r["dual"], r["formal_codegrees"]
    k, D = r["entry"], r["global_fp_dimension"]
    require(len(n) == len(d) == len(dual) == 6 and d[0] == 1, k, "rank and unit dimension")
    require(all(isinstance(v, int) and v > 0 and D % v == 0 for v in d), k, "integral 1-Frobenius type")
    require(sum(v*v for v in d) == D, k, "global dimension")
    require(all(len(row) == 6 and all(len(col) == 6 and all(type(v) is int and v >= 0 for v in col)
                                      for col in row) for row in n), k, "tensor shape and positivity")
    for i, j in product(BASIS, repeat=2):
        require(n[0][i] == n[i][0] == unit_vector(i), k, "unit")
        require(dual[dual[i]] == i and n[i][j][0] == int(dual[i] == j), k, "duality")
        require(sum(a*v for a, v in zip(n[i][j], d)) == d[i]*d[j], k, "Perron character")
        for h in BASIS:
            require(n[i][j][h] == n[dual[j]][dual[i]][dual[h]], k, "based involution")
            require(n[i][j][h] == n[dual[i]][h][j] == n[h][dual[j]][i], k, "Frobenius reciprocity")
            for t in BASIS:
                left = sum(n[i][j][a]*n[a][h][t] for a in BASIS)
                right = sum(n[j][h][a]*n[i][a][t] for a in BASIS)
                require(left == right, k, "associativity")

    comm = all(n[i][j] == n[j][i] for i, j in product(BASIS, repeat=2))
    require(comm == (k != 1), k, "commutativity flag")
    if comm:
        # In the regular representation of a commutative based ring,
        # sum_i b_i b_i^* has one eigenvalue f for each scalar character.
        c = [sum(n[i][dual[i]][j] for i in BASIS) for j in BASIS]
        casimir = [[sum(c[t]*n[t][i][j] for t in BASIS) for j in BASIS] for i in BASIS]
        power = [unit_vector(j) for j in BASIS]
        require(len(fs) == 6, k, "six scalar characters")
        for exponent in range(1, 7):
            power = matrix_product(power, casimir)
            require(sum(power[i][i] for i in BASIS) == sum(f**exponent for f in fs),
                    k, f"formal codegrees, Casimir moment {exponent}")
    else:
        # Every basis element is group-like. The unique nonabelian group of
        # order six has irreducible degrees 1,1,2 and codegrees |G|/degree.
        require(d == [1]*6 and sorted(fs) == [3, 6, 6], k, "symmetric group ring")


def invertible_orbits(n, a):
    remaining = set(BASIS)
    perm = [n[a][i].index(1) for i in BASIS]
    orbits = []
    while remaining:
        x = min(remaining)
        orbit = []
        while x in remaining:
            orbit.append(x)
            remaining.remove(x)
            x = perm[x]
        orbits.append(orbit)
    return orbits


def orbit_quotient(dims, orbits):
    # For C_p-equivariantization, an orbit of p lifted simples descends
    # to one simple of the same dimension. A fixed lifted simple descends
    # to p underlying simples of FP dimension d/p.
    p = len(orbits[0])
    vals = []
    for orbit in orbits:
        if len(orbit) == p:
            vals.append(Fraction(dims[orbit[0]]))
        else:
            if len(orbit) != 1:
                raise ValueError("Expected a prime-order action")
            vals.extend([Fraction(dims[orbit[0]], p)] * p)
    return sorted(vals)


def analyze(r):
    n, dual, d = r["N"], r["dual"], r["fp_dimensions"]
    s = supports(n)
    subrings = based_subrings(s, dual)
    seed = frozenset.union(*(s[i][dual[i]] for i in BASIS))
    adjoint = frozenset.intersection(*(a for a in subrings if seed <= a))
    proper = {a: sum(d[i]**2 for i in a) for a in subrings if a != FULL}
    actions = {a: invertible_orbits(n, a) for a in BASIS if d[a] == 1}
    quotients = {a: orbit_quotient(d, orbits) for a, orbits in actions.items()
                 if len(orbits[0]) in (2, 3, 5)}
    full_squares = [i for i in BASIS if s[i][dual[i]] == FULL]
    return dict(proper=proper, adjoint=adjoint, actions=actions, quotients=quotients,
                full_squares=full_squares)


def canonical_tensor(r):
    # Filter on dimensions before taking a lexicographic canonical form.
    # The positive dimension character is intrinsic. Every based isomorphism
    # preserves its entries. Tuples permit coefficients larger than 255.
    d, n = r["fp_dimensions"], r["N"]
    return (tuple(d), min(tuple(n[i][j][k] for i in p for j in p for k in p)
                          for tail in permutations(BASIS[1:]) for p in [(0,)+tail]
                          if all(d[i] == d[p[i]] for i in BASIS)))


def inspections(r, audit):
    k, d, D = r["entry"], r["fp_dimensions"], r["global_fp_dimension"]
    n, dual, fs = r["N"], r["dual"], r["formal_codegrees"]
    proper = audit["proper"]
    subdims = set(proper.values())
    actions = audit["actions"]
    orders = sorted(len(orbits[0]) for orbits in actions.values())
    quotients = audit["quotients"]

    def test(condition, message):
        require(condition, k, message)

    def expect_quotients(p, expected):
        selected = [dims for a, dims in quotients.items() if len(actions[a][0]) == p]
        test(bool(selected) and all(dims == sorted(expected) for dims in selected),
             f"all order-{p} invertible orbit quotients")

    def prefix(dims):
        a = frozenset(range(len(dims)))
        test(a in proper and tuple(d[:len(dims)]) == dims, "initial closed subring "+str(dims))

    for entries, typ in FORBIDDEN_INITIAL_TYPE.items():
        if k in entries:
            prefix(typ)

    # Perfect entries and the two rank-five extensions of Rep(A5).
    if k == 30:
        test(subdims == {1}, "simple based ring")
    if k in (44, 48):
        prefix((1, 3, 3, 4, 5))
        test(subdims == {1, 60} and len(proper) == 2, "unique nontrivial proper subring")
        test(n[5][5] == d[:5]+[{44: 28, 48: 59}[k]], "extension square")
        for i in range(5):
            test(n[i][5] == n[5][i] == [0]*5+[d[i]], "regular-dimension exterior module")
        # Familiar tensor products from the A5 character table (two 3s,
        # followed by 4 and 5). Exchanging the two 3s preserves this table.
        a5 = {"11": "014", "12": "34", "13": "234", "14": "1234",
              "22": "024", "23": "134", "24": "1234",
              "33": "01234", "34": "12344", "44": "0123344"}
        for ij, summands in a5.items():
            i, j = map(int, ij)
            test(n[i][j] == [summands.count(str(l)) for l in BASIS], "Rep(A5) products")

    # Subring search for the auxiliary Frobenius complement H.
    orders_H = {11: 5, 12: 3, 25: 6, 32: 14, 33: 10, 34: 10, 38: 21}
    if k in orders_H:
        candidates = [a for a, dimension in proper.items() if dimension >= max(d) and D % dimension == 0]
        h = orders_H[k]
        test(bool(candidates) and all(proper[a] == h for a in candidates), "proper |H| candidates")
        test(all(d[i] == h for a in candidates for i in FULL-a), "outside simples of degree |H|")

    if k in (13, 22, 23, 24, 27, 35, 36, 37, 39, 40, 44, 48):
        test(any(d[i] == max(d) for i in audit["full_squares"]), "a largest simple times its dual contains all simples")
    if k in (*range(15, 20), 28, 29):
        test(audit["adjoint"] == FULL, "full adjoint subring")
    if k in (7, 8):
        test(fs.count(D) == 1 and audit["adjoint"] == FULL, "unique maximal codegree and full adjoint subring")
        test(sum(n[i][i][i] for i in range(2, 6)) == (1 if k == 7 else 4), "dihedral versus elementary-abelian kernel")
    if k in (22, 23, 24):
        test(orders == [1, 3, 3], "cyclic group of invertibles of order three")
        expect_quotients(3, [1]*4+[2]*6)
    if k in (35, 36, 37, 39, 40):
        upper, required_subrings = {
            300: (25, {1, 3, 12}), 420: (21, {1, 2, 4, 20}), 600: (25, {1, 2, 6, 24})
        }[D]
        test(max(f for f in fs if f < D) == upper and fs.count(D) == 1, "largest non-Perron codegree")
        test(subdims == required_subrings, "proper subring dimensions")
        p, quotient = {300: (3, [1]*4+[4]*6), 420: (2, [1, 1, 2, 2, 10, 10]),
                       600: (2, [1, 1, 1, 3, 12, 12])}[D]
        expect_quotients(p, quotient)

    if k in (6, 10, 21, 27):
        test(orders == [1, 2, 4, 4], "cyclic group of invertibles of order four")
    if k == 6:
        test(dual[4] == 5 and n[4][4] == [0,0,0,0,0,2] and n[4][5] == [1,1,1,1,0,0],
             "degree-two dual pair products")
        test(audit["adjoint"] == frozenset(range(4)), "pointed adjoint subring")
    if k in (9, 13, 26):
        test(orders == [1, 2, 2, 2], "Klein four invertibles")
    if k in (9, 10, 20, 21, 26):
        prefix(tuple(d[:5]))
        test(n[4][4] == [1,1,1,1,3 if k == 26 else 0,0], "rank-five near-group subring")
        test(all(n[i][5] == [0]*5+[d[i]] for i in range(5)), "rank-one exterior module")
    if k == 13:
        expect_quotients(2, [1,1,2,2,2,2])
    if 15 <= k <= 19:
        test(orders == [1,2], "order-two sign")
        test(subdims == ({1,2,10} if k <= 17 else {1,2,6}), "proper subring dimensions")
        test(fs.count(D) == 1, "unique maximal codegree")
    if k == 15:
        test(n[1][4] == unit_vector(4) and n[1][5] == unit_vector(5) and min(fs) == 2,
             "sign fixes both fives and the least codegree is two")
        test(Fraction(5,2) in quotients[1], "nonintegral rational quotient dimension")
    if k in (16, 17):
        test(n[1][4] == unit_vector(5) and n[1][5] == unit_vector(4), "sign exchanges the fives")
        test(dual[4] == (4 if k == 16 else 5), "duality of fives")
        expect_quotients(2, [1]*5+[5])
    if k in (18, 19):
        test(n[1][3] == unit_vector(4) and n[1][4] == unit_vector(3), "sign exchanges the threes")
        test(dual[3] == (3 if k == 18 else 4), "duality of threes")
        expect_quotients(2, [1,1,1,3,3,3])
    if k == 27:
        test(subdims == {1,2,4,20} and fs == [4,4,4,5,24,120], "dimension-120 subrings and codegrees")
        expect_quotients(2, [1,1,2,2,5,5])
    if k in (28, 29):
        test(orders == [1,2] and subdims == {1,2,6,24}, "dimension-168 sign and subrings")
        expect_quotients(2, [1,1,1,3,6,6])


def run(data):
    rows = data["entries"]
    require([r["entry"] for r in rows] == list(range(1, 59)), "all", "complete printed index set")
    require([r["entry"] for r in rows if r["fp_dimensions"].count(1) == 1] == [30, 44, 48],
            "all", "list of perfect entries")
    require([r["entry"] for r in rows if r["global_fp_dimension"] > 600] == list(range(41, 59)),
            "all", "entries above 600")
    squarefree = {r["global_fp_dimension"] for r in rows if r["global_fp_dimension"] <= 600 and
                  all(r["global_fp_dimension"] % (i*i) for i in range(2, isqrt(r["global_fp_dimension"])+1))}
    require(squarefree == {6, 30, 114, 210, 462}, "all", "squarefree dimensions through 600")
    require({r["entry"] for r in rows if r["manuscript_status"] == "realized"} == REALIZED,
            "all", "realized entries recorded by the manuscript")
    fingerprints = set()
    audits = {}
    for r in rows:
        k = r["entry"]
        require(r["repository_row"] == SWAPS.get(k,k), k, "published-to-ancillary index")
        check_tables(r)
        fp = canonical_tensor(r)
        require(fp not in fingerprints, k, "duplicate based ring")
        fingerprints.add(fp)
        audits[k] = analyze(r)
        inspections(r, audits[k])
    return audits


def report(r, a):
    return {"entry": r["entry"], "repository_row": r["repository_row"], "global_dimension": r["global_fp_dimension"],
            "simple_dimensions": r["fp_dimensions"], "formal_codegrees": r["formal_codegrees"],
            "proper_based_subrings": [{"indices": sorted(s), "dimension": dim} for s, dim in a["proper"].items()],
            "adjoint_basis": sorted(a["adjoint"]), "full_products_with_dual": a["full_squares"],
            "invertible_left_action_cycles": a["actions"],
            "prime_order_orbit_quotient_dimensions": {k: [str(d) for d in ds] for k, ds in a["quotients"].items()},
            "manuscript_status": r["manuscript_status"], "manuscript_argument": r["manuscript_argument"]}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--entry", type=int, choices=range(1,59), action="append", default=[], metavar="N")
    parser.add_argument("--all", action="store_true", help="show the detailed inspections for all 58 entries")
    parser.add_argument("--compare-source", type=Path, help="JSON conversion of the authors' 1FrobR6.txt")
    opt = parser.parse_args()
    data = json.loads((HERE/"integral_census.json").read_text(encoding="utf-8"))
    audits = run(data)
    if opt.compare_source:
        source = json.loads(opt.compare_source.read_text(encoding="utf-8"))
        for r in data["entries"]:
            k = r["entry"]
            fs = r["formal_codegrees"] if k != 1 else "NonCommutative"+str(r["formal_codegrees"])
            require(source[r["repository_row"]-1] ==
                    [r["global_fp_dimension"], r["fp_dimensions"], r["dual"], fs, r["N"]],
                    k, "agreement with the external source")
    if opt.all or opt.entry:
        for r in data["entries"]:
            if opt.all or r["entry"] in opt.entry:
                print(json.dumps(report(r, audits[r["entry"]]), ensure_ascii=False))
    else:
        print("Verified 58 distinct integral candidate tensors and the table inspections for the rank-six classification.")
