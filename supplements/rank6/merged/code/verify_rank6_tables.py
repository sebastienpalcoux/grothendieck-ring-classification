"""Build or independently check the rank-six tensor supplement (Python 3, standard library).

Default: check the adjacent JSON against the defining products and the based-ring
axioms; pass --write to regenerate it. N[i][j][k] is [basis[k] : basis[i]*basis[j]].
"""
import argparse
import json
import re
from itertools import permutations, product
from pathlib import Path

OUTPUT = Path(__file__).with_name("classified_rank6_tables.json")


def table(size, rule):
    """The rule returns a list of output indices, with repetition for multiplicity."""
    return [[[outputs.count(k) for k in range(size)]
             for j in range(size) for outputs in [list(rule(i, j))]]
            for i in range(size)]


def outputs(tensor, i, j):
    return [k for k, multiplicity in enumerate(tensor[i][j])
            for _ in range(multiplicity)]


def commutative_table(size, entries):
    def rule(i, j):
        if i == 0 or j == 0:
            return [i + j]
        return entries[min(i, j), max(i, j)]
    return table(size, rule)


def cyclic(size):
    return table(size, lambda i, j: [(i+j) % size])


def product_table(left, right):
    n = len(left)
    def rule(i, j):
        return [a+n*b for b in outputs(right, i//n, j//n)
                for a in outputs(left, i % n, j % n)]
    return table(n * len(right), rule)


def two_grade(even, action, dual):
    n, m = len(even), len(dual)
    def rule(i, j):
        if i < n and j < n:
            return outputs(even, i, j)
        if i >= n and j >= n:
            return [a for a in range(n) for _ in range(action[a][i-n][dual[j-n]])]
        a, u = (i, j-n) if i < n else (j, i-n)
        return [n + v for v in range(m) for _ in range(action[a][u][v])]
    return table(n+m, rule)


def s3_table(hecke):
    words = ["", "x", "y", "xy", "yx", "xyx"]
    def step(perm, letter):
        p = 0 if letter == "x" else 1
        v = list(perm)
        v[p], v[p+1] = v[p+1], v[p]
        return tuple(v)
    def perm_for(word):
        perm = (0, 1, 2)
        for letter in word:
            perm = step(perm, letter)
        return perm
    perms = list(map(perm_for, words))
    def rule(i, j):
        terms = [perms[i]]
        for letter in words[j]:
            updated = []
            pos = 0 if letter == "x" else 1
            for perm in terms:
                updated.append(step(perm, letter))
                if hecke and perm[pos] > perm[pos+1]:
                    updated.append(perm)
            terms = updated
        return [perms.index(p) for p in terms]
    return table(6, rule)


def haagerup():
    def rule(i, j):
        if i < 3:
            return [(i+j) % 3 + (3 if j >= 3 else 0)]
        if j < 3:
            return [3+(i-j) % 3]
        return [(i-j) % 3, 3, 4, 5]
    return table(6, rule)


def regular_extension(even, square):
    n = len(even)
    def rule(i, j):
        terms = outputs(even, i % n, j % n)
        if i >= n and j >= n:
            return [z for v in terms for z in outputs(even, v, square)]
        offset = n if (i >= n) != (j >= n) else 0
        return [offset + v for v in terms]
    return table(2*n, rule)


def rank_one_extension(even, dimensions):
    action = [[[d]] for d in dimensions]
    return two_grade(even, action, [0])


def ring_record(name, sector, basis, tensor, source):
    dual = [[j for j in range(6) if tensor[i][j][0]] for i in range(6)]
    assert all(len(row) == 1 for row in dual)
    return dict(name=name, sector=sector, source=source, basis=basis,
                dual=[row[0] for row in dual], N=tensor)


# Each word lists the indices of simple summands, with multiplicity.
# Words are the products (1,1), (1,2), ..., (1,5), (2,2), ..., (5,5).
# The first two numbers are the printed entry and the 1-based repository row.
ABDP_PRODUCTS = [
    (2, 2, [1, 1, 1, 1, 1, 1], [6, 6, 6, 6, 6, 6],
     "0 4 5 2 3 5 1 3 0 2 0 4 5 1 2"),
    (3, 3, [1, 1, 1, 1, 2, 2], [4, 4, 6, 6, 12, 12],
     "0 3 2 5 4 0 1 5 4 0 4 5 035 124 035"),
    (4, 4, [1, 1, 1, 1, 2, 2], [4, 4, 4, 12, 12, 12],
     "0 3 2 4 5 0 1 4 5 0 4 5 55 0123 44"),
    (5, 5, [1, 1, 1, 1, 2, 2], [4, 4, 6, 6, 12, 12],
     "0 3 2 4 5 1 0 5 4 1 5 4 015 234 015"),
    (7, 7, [1, 1, 2, 2, 2, 2], [2, 9, 9, 9, 9, 18],
     "0 2 3 4 5 015 45 34 23 013 25 24 012 35 014"),
    (8, 8, [1, 1, 2, 2, 2, 2], [2, 9, 9, 9, 9, 18],
     "0 2 3 4 5 012 45 35 34 013 25 24 014 23 015"),
    (9, 9, [1, 1, 1, 1, 2, 4], [4, 4, 4, 8, 12, 24],
     "0 3 2 4 5 0 1 4 5 0 4 5 0123 55 01234455"),
    (14, 14, [1, 1, 1, 1, 4, 4], [4, 4, 4, 9, 9, 36],
     "0 3 2 4 5 1 0 4 5 1 4 5 0123455 4455 0123445"),
    (16, 15, [1, 1, 2, 2, 5, 5], [4, 4, 5, 5, 12, 60],
     "0 2 3 5 4 013 23 45 45 012 45 45 0234455 1234455 0234455"),
    (18, 18, [1, 1, 2, 3, 3, 6], [3, 4, 4, 12, 15, 60],
     "0 2 4 3 5 012 34 34 55 025 125 3455 025 3455 01223344555"),
    (20, 20, [1, 1, 1, 1, 2, 8], [4, 4, 4, 8, 9, 72],
     "0 3 2 4 5 0 1 4 5 0 4 5 0123 55 0123445555555"),
    (30, 30, [1, 3, 3, 6, 7, 8], [3, 4, 7, 7, 8, 168],
     "23 05 245 345 1345 13 145 345 2345 033455 1234455 12334455 012334455 123344555 01233444555"),
]


def add_integral_rings(rings):
    source = "Alekseyev–Bruns–Dong–Palcoux, arXiv:2507.07023, Appendix A.2.1"
    # The symmetric group ring already occurs in the noncommutative list.
    rings[0].update(abdp_entry=1, abdp_repository_row=1, fp_dimensions=[1]*6,
                    global_fp_dimension=6, formal_codegrees=[3,6,6], source=source+", entry 1")
    for entry, repository_row, dimensions, codegrees, words in ABDP_PRODUCTS:
        pairs = [(i,j) for i in range(1,6) for j in range(i,6)]
        terms = [list(map(int, word)) for word in words.split()]
        assert len(terms) == len(pairs)
        tensor = commutative_table(6, dict(zip(pairs,terms)))
        record = ring_record(f"ABDP {entry}", "integral", ["1","b1","b2","b3","b4","b5"],
                             tensor, source+f", entry {entry}")
        record.update(abdp_entry=entry, abdp_repository_row=repository_row,
                      fp_dimensions=dimensions, global_fp_dimension=sum(d*d for d in dimensions),
                      formal_codegrees=codegrees)
        rings.append(record)


def check_abdp_catalogue(records, path):
    catalogue = json.loads(path.read_text(encoding="utf-8"))
    for r in records:
        if "abdp_entry" in r:
            dimension, dims, dual, degrees, tensor = catalogue[r["abdp_repository_row"]-1]
            assert r["fp_dimensions"] == dims and dimension == r["global_fp_dimension"]
            if r["abdp_entry"] == 1:
                assert degrees == "NonCommutative"+str(r["formal_codegrees"])
                assert canonical_tensor(tensor) == canonical_tensor(r["N"])
            else:
                assert r["formal_codegrees"] == degrees and r["dual"] == dual
                assert r["N"] == tensor


def check_integral_record(r):
    n, d, dual = r["N"], r["fp_dimensions"], r["dual"]
    assert sum(x*x for x in d) == r["global_fp_dimension"]
    for i,j in product(range(6),repeat=2):
        assert sum(m*v for m,v in zip(n[i][j],d)) == d[i]*d[j]
    if r["abdp_entry"] == 1:
        assert r["formal_codegrees"] == [3,6,6]
        return
    # The Casimir in a commutative based ring has the formal codegrees as
    # eigenvalues. The traces of the first six powers determine this multiset.
    c = [sum(n[i][dual[i]][k] for i in range(6)) for k in range(6)]
    casimir = [[sum(c[k]*n[k][i][j] for k in range(6)) for j in range(6)] for i in range(6)]
    power = [[int(i==j) for j in range(6)] for i in range(6)]
    for exponent in range(1,7):
        power = [[sum(power[i][k]*casimir[k][j] for k in range(6))
                  for j in range(6)] for i in range(6)]
        assert sum(power[i][i] for i in range(6)) == sum(f**exponent for f in r["formal_codegrees"])


def build():
    rings = []
    def add(name, sector, labels, tensor, source):
        rings.append(ring_record(name, sector, labels.split(), tensor, source))

    nc = "noncommutative"
    graded = "nonintegral global dimension, nontrivial faithful grading"
    weak = "strictly weakly integral"
    wd = "Wang–Dong–Li, arXiv:2609.23559v2, "
    add("Z[S3]", nc, "1 x y xy yx xyx", s3_table(False), "Noncommutative classification")
    add("Haagerup", nc, "1 g g^2 rho g*rho g^2*rho", haagerup(), "Noncommutative classification")
    add("TT3", nc, "1 x y xy yx xyx", s3_table(True), "Noncommutative classification")

    fib = commutative_table(2, {(1,1): [0,1]})
    h = commutative_table(3, {(1,1):[0], (1,2):[2], (2,2):[0,1,2,2]})
    adj = commutative_table(3, {(1,1):[0,2], (1,2):[1,2], (2,2):[0,1,2]})
    add("Fib x C3", graded, "1 f g gf g^2 g^2f", product_table(fib,cyclic(3)), "Graded classification, (2,2,2)")
    add("Ad(SU(2)_5) x C2", graded, "1 y z t yt zt", product_table(adj,cyclic(2)), "Graded classification, regular (3,3)")
    for square in (0,1):
        label = "1" if square == 0 else "g"
        add(f"Ad(E6), regular, t^2={label}", graded, "1 g x t gt xt",
            regular_extension(h,square), "Graded classification, regular (3,3)")
    identity3 = [[1,0,0],[0,1,0],[0,0,1]]
    swap3 = [[0,1,0],[1,0,0],[0,0,1]]
    exceptional = [[1,1,1],[1,1,1],[1,1,0]]
    for odd_dual in ([0,1,2],[1,0,2]):
        label = "fixed" if odd_dual[0] == 0 else "exchanged"
        add(f"Ad(E6), exceptional, {label}", graded, "1 g x u v w",
            two_grade(h,[identity3,swap3,exceptional],odd_dual), "Graded classification, exceptional (3,3)")

    identity = [[1,0],[0,1]]
    swap = [[0,1],[1,0]]
    p = [[0,1],[1,1]]
    q = [[0,1],[1,2]]
    fib_c2 = product_table(cyclic(2),fib)
    add("Fib x Ising", graded, "1 g x gx u v",
        two_grade(fib_c2,[identity,identity,p,p],[0,1]), "Graded classification, (4,2)")
    add("Fib square, permutation extension", graded, "1 x y xy u v",
        two_grade(product_table(fib,fib),[identity,p,p,[[1,1],[1,2]]],[0,1]), "Graded classification, (4,2)")
    su6 = commutative_table(4, {(1,1):[0], (1,2):[3], (1,3):[2],
                                (2,2):[0,2,3], (2,3):[1,2,3], (3,3):[0,2,3]})
    add("Ad(SU(2)_6), diagonal fermion condensation", graded, "1 g x gx u v",
        two_grade(su6,[identity,identity,q,q],[0,1]), "Graded classification, (4,2)")

    klein = table(4,lambda i,j:[i^j])
    cases = [(klein,[identity,identity,swap,swap]),(cyclic(4),[identity,swap,identity,swap])]
    for group_index,(even,action) in enumerate(cases):
        for dual_index,odd_dual in enumerate(([0,1],[1,0])):
            num = 1+2*group_index+dual_index
            add(f"WDL R{num}", weak, "1 X1 X2 X3 M1 M2", two_grade(even,action,odd_dual),wd+"Theorem 3.3")
    dihedral = commutative_table(4,{(1,1):[0],(1,2):[2],(1,3):[3],
                                     (2,2):[0,1,3],(2,3):[2,3],(3,3):[0,1,2]})
    full = [[1,1],[1,1]]
    for num,odd_dual in [(5,[0,1]),(6,[1,0])]:
        add(f"WDL R{num}",weak,"1 X Y Z M N",two_grade(dihedral,[identity,swap,full,full],odd_dual),wd+"Theorem 3.4")
    add("WDL R9",weak,"1 g g^2 g^3 g^4 N",rank_one_extension(cyclic(5),[1]*5),wd+"Theorem 3.6(1)")
    d8 = rank_one_extension(klein,[1]*4)
    add("WDL R10",weak,"1 X1 X2 X3 M N",rank_one_extension(d8,[1,1,1,1,2]),wd+"Theorem 3.6(2)")
    add_integral_rings(rings)
    return {"rank":6, "convention":"Basis labels are in index order, starting at zero with the tensor unit. N[i][j][k] is the multiplicity of basis[k] in basis[i] times basis[j]. dual[i] is the index dual to i.",
            "scope":"The three noncommutative rings, nine rings in the graded classification at nonintegral global dimension, eight strictly weakly integral rings in Wang–Dong–Li Table 1, and thirteen integral rings. The symmetric group ring occurs in both the integral and noncommutative classifications and is recorded once. For integral entries, abdp_entry labels the printed list and abdp_repository_row is one-based in 1FrobR6.txt. Printed entry 16 corresponds to repository row 15.",
            "rings":rings}


def canonical_tensor(n):
    return min(bytes(n[i][j][k] for i in order for j in order for k in order)
               for tail in permutations(range(1,6)) for order in [(0,)+tail])


def check(data):
    fingerprints = set()
    for r in data["rings"]:
        n, dual = r["N"], r["dual"]
        assert len(set(r["basis"])) == len(n) == len(dual) == 6
        assert all(len(row) == 6 and all(len(cell)==6 for cell in row) for row in n)
        assert all(isinstance(a,int) and a>=0 for row in n for cell in row for a in cell)
        for i,j,k in product(range(6),repeat=3):
            assert n[0][i][j] == n[i][0][j] == int(i==j)
            assert dual[dual[i]] == i and n[i][j][0] == int(dual[i]==j)
            assert n[i][j][k] == n[dual[j]][dual[i]][dual[k]]
            assert n[i][j][k] == n[dual[i]][k][j] == n[k][dual[j]][i]
            for l in range(6):
                assert sum(n[i][j][a]*n[a][k][l] for a in range(6)) == sum(n[j][k][a]*n[i][a][l] for a in range(6))
        commutative = all(n[i][j] == n[j][i] for i,j in product(range(6),repeat=2))
        assert commutative == (r["sector"] != "noncommutative"), r["name"]
        if "abdp_entry" in r:
            check_integral_record(r)
        fingerprint = canonical_tensor(n)
        assert fingerprint not in fingerprints, r["name"]
        fingerprints.add(fingerprint)
    assert len(fingerprints) == 32
    integral = {r["abdp_entry"]:r for r in data["rings"] if "abdp_entry" in r}
    assert set(integral) == {1,2,3,4,5,7,8,9,14,16,18,20,30}
    assert integral[16]["formal_codegrees"] == [4,4,5,5,12,60]
    assert integral[16]["N"][1][4][5] == integral[16]["N"][1][5][4] == 1
    assert sum(integral[7]["N"][i][i][i] for i in range(2,6)) == 1
    assert sum(integral[8]["N"][i][i][i] for i in range(2,6)) == 4


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write",action="store_true",help="regenerate the JSON supplement")
    parser.add_argument("--compare-abdp", type=Path, metavar="CATALOGUE.json",
                        help="compare against the authors’ 1FrobR6.txt data in JSON form")
    opt=parser.parse_args()
    expected=build()
    if opt.write:
        check(expected)
        raw = json.dumps(expected, ensure_ascii=False, indent=2)
        raw = re.sub(r"\[\s*\d+(?:,\s*\d+){5}\s*\]", lambda m: "["+", ".join(re.findall(r"\d+", m[0]))+"]", raw)
        OUTPUT.write_text(raw+"\n", encoding="utf-8")
    actual=json.loads(OUTPUT.read_text(encoding="utf-8"))
    assert actual == expected, "Stored data disagree with the defining products"
    check(actual)
    if opt.compare_abdp:
        check_abdp_catalogue(actual["rings"], opt.compare_abdp)
    print("Verified 32 rank-six tensors, including associativity, duality, reciprocity and all 120 unit-preserving relabellings.")
