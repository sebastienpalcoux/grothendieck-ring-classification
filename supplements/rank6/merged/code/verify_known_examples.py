"""Regenerate and verify the additional rank-six examples; Python 3 standard library.

Run alongside verify_rank6_tables.py, classified_rank6_tables.json and
known_rank6_examples.json. Pass --write to regenerate the latter file.
The additional tables are compared with each other and with the first 32 tables
over all 120 permutations of the nonunit basis elements.
"""
import argparse
import json
from itertools import permutations, product
from pathlib import Path

from verify_rank6_tables import canonical_tensor, commutative_table, product_table, table

HERE = Path(__file__).resolve().parent
OUT = HERE/"known_rank6_examples.json"
BASIS = range(6)
LPR = "Liu–Palcoux–Ren, Lett. Math. Phys. 112 (2022), 54, section 3.6, rank-six entry "
KLEIN = "Meng–Yu, Classification of some Z/2Z x Z/2Z-quadratic fusion categories of rank 6, arXiv:2608.06064v2"


def adjoint_su2(level):
    # In the adjoint subcategory the allowed highest weights are the even
    # integers between 0 and the level. This is the truncated Clebsch–Gordan rule.
    def multiply(i, j):
        largest = min(i+j, level-i-j)
        return range(abs(i-j), largest+1)
    return table(level//2+1, multiply)


def near_cyclic_five():
    def multiply(i, j):
        if i < 5 and j < 5:
            return [(i+j) % 5]
        if i == j == 5:
            return [0,1,2,3,4]+[5]*5
        return [5]
    return table(6, multiply)


def klein_quadratic(m, n, exchanged):
    # Elements 0,1,2,3 are respectively 1,h,g,hg. The element h fixes
    # X,Y; g exchanges them. For the dual pair the unit occurs in XY.
    def multiply(i, j):
        if i < 4 and j < 4:
            return [i ^ j]
        if i < 4 or j < 4:
            g, u = (i, j) if i < 4 else (j, i)
            return [4+((u-4) ^ (g//2))]
        shifted = (i != j)
        coset = [2,3] if shifted != exchanged else [0,1]
        x, y = (n, m) if shifted else (m, n)
        return coset + [4]*x + [5]*y
    return table(6, multiply)


def from_triangle(words):
    # In lexicographic order (1,1), (1,2), ..., (5,5), each character is
    # the index of a summand. Repetition of a character is multiplicity.
    terms = [list(map(int, word)) for word in words.split()]
    pairs = [(i, j) for i in range(1,6) for j in range(i,6)]
    if len(terms) != len(pairs):
        raise ValueError("Each upper triangle needs 15 products.")
    return commutative_table(6, dict(zip(pairs, terms)))


def adjoint_basis(n, dual):
    support = {k for i in BASIS for k in BASIS if n[i][dual[i]][k]}
    while True:
        closure = support | {dual[i] for i in support}
        closure |= {k for i in support for j in support for k in BASIS if n[i][j][k]}
        if closure == support:
            return sorted(support)
        support = closure


def record(name, basis, n, source, lpr_entry=None):
    dual = [next(j for j in BASIS if n[i][j][0]) for i in BASIS]
    r = {"name": name, "basis": basis.split(), "dual": dual, "source": source,
         "maximum_multiplicity": max(v for row in n for col in row for v in col),
         "adjoint_basis": adjoint_basis(n, dual), "N": n}
    if lpr_entry is not None:
        r["lpr_rank_six_entry"] = lpr_entry
    return r


PUBLISHED_TRIANGLES = [
    ("Extended Haagerup EH1", "1 f(2) f(4) f(6) P' Q'",
     "012 123 2345 3445 34 012345 12334445 233344455 23445 0122333344444555 122233333444444555 1233344455 01122233333344444445555 122333444455 0233445",
     "Grossman–Morrison–Penneys–Peters–Snyder, The Extended Haagerup fusion categories, section 2.1 (arXiv:1810.06076)."),
    ("Asaeda–Haagerup AH1", "1 psi chi sigma zeta tau",
     "014 25 45 1345 23455 0125 345 3455 1234455 02345 123455 12344555 012344555 122334445555 011223334444555555",
     "Grossman–Izumi–Snyder, The Asaeda–Haagerup fusion categories, Appendix A, Table 2."),
    ("Adjoint B2 at l=9", "1 X1 X2 X3 X4 X5",
     "023 14 134 2345 45 035 234 1345 24 012345 123445 345 01233445 1234 013",
     "Schopieray, Non-pseudounitary fusion, Example 1 and Figure 1 (arXiv:2010.02958)."),
    ("Ad(D10)", "1 f(2) f(4) f(6) P Q",
     "012 123 2345 35 34 012345 123345 234 235 01223345 1235 1234 024 13 025",
     "Edie-Michell, The Brauer-Picard groups of the fusion categories coming from the ADE subfactors, Section 4 (arXiv:1709.04721, p. 20). Kirillov–Ostrik, arXiv:math/0101219, Theorems 4.5, 6.5 and section 7: local modules of 1 plus V16 in SU(2)_16. Independently verified as the PSO(8)_3 based ring by exact Weyl character identities. For both this and the distinct B2 modular rule see Ng–Rowell–Wang–Wen, Reconstruction of modular data from SL(2,Z) representations, Table 2, doi:10.1007/s00220-023-04775-w."),
    ("G2 at level 3", "(0,0) (1,0) (2,0) (0,1) (3,0) (1,1)",
     "0123 12345 125 245 2345 01223455 12345 12345 122345 0234 235 1245 0124 1235 012345",
     "Coquereaux–Rais–Tahri, Exceptional quantum subgroups for the rank two Lie algebras B2 and G2, section 4.4 (arXiv:1001.5416). Short fundamental-weight coordinate first. The verifier checks every character identity by exact Weyl sums in Q(zeta_21)."),
]


def build():
    fib = commutative_table(2, {(1,1): [0,1]})
    rep_s3 = commutative_table(3, {(1,1):[0], (1,2):[2], (2,2):[0,1,2]})
    ad_e6 = commutative_table(3, {(1,1):[0], (1,2):[2], (2,2):[0,1,2,2]})
    rings = [
        record("Fib x Rep(S3)", "1 f s fs t ft", product_table(fib,rep_s3), LPR+"23.", 23),
        record("Fib x Ad(SU(2)_5)", "1 f V2 fV2 V4 fV4", product_table(fib,adjoint_su2(5)), LPR+"27.", 27),
        record("Ad(SU(2)_10)", "1 V2 V4 V6 V8 V10", adjoint_su2(10), LPR+"34.", 34),
        record("Ad(SU(2)_11)", "1 V2 V4 V6 V8 V10", adjoint_su2(11), LPR+"37.", 37),
        record("Fib x Ad(E6)", "1 f g fg x fx", product_table(fib,ad_e6),
               "Deligne product of the Fibonacci category and the rank-three even part of E6. See Ostrik, Pivotal fusion categories of rank 3 (2015), Theorem 1.1."),
        record("C5 near-group, multiplicity 5", "1 g g2 g3 g4 x", near_cyclic_five(),
               "Evans–Gannon, Near-group fusion categories and their doubles, Adv. Math. 255 (2014), 586–640; Edie-Michell–Kennedy Hill, A graph planar algebra approach to near-group categories (arXiv:2609.26684)."),
        record("Klein four R(4,6)", "1 h g gh X Y", klein_quadratic(4,6,False),
               KLEIN+"; quantum subgroup category C(4,8,4)."),
        record("Klein four R'(2)", "1 h g gh X Y", klein_quadratic(2,2,True),
               KLEIN+"; de-equivariantization of a near-group category of type C2 x C4 + 8."),
    ]
    for name, basis, triangle, source in PUBLISHED_TRIANGLES:
        rings.append(record(name, basis, from_triangle(triangle), source))
    return {"rank": 6, "scope": "Additional realized examples in the commutative, trivially graded part of the rank-six problem. The companion file classified_rank6_tables.json contains 32 other realized tables.",
            "convention": "Basis labels are in index order, starting at zero with the tensor unit. N[i][j][k] is the multiplicity of basis[k] in basis[i] times basis[j]. adjoint_basis lists the indices generated by all products i times dual[i].",
            "rings": rings}


def verify_alternant_characters(n, raw, modulus, cyclotomic):
    # Multiply first in the group ring of a cyclic group, then reduce modulo
    # Phi_modulus. Character equations and orthogonality avoid division.
    degree = len(cyclotomic)-1
    def reduce(poly):
        poly = list(poly)
        for i in range(modulus-1, degree-1, -1):
            coefficient = poly[i]
            for j, a in enumerate(cyclotomic):
                poly[i-degree+j] -= coefficient*a
        return poly[:degree]

    def multiply(f, g):
        poly = [0]*modulus
        for i, a in enumerate(f):
            for j, b in enumerate(g):
                poly[(i+j)%modulus] += a*b
        return reduce(poly)

    A = [[reduce(cell) for cell in row] for row in raw]
    # Weyl/Kac–Peterson orthogonality implies these simultaneous
    # character equations determine all the multiplication coefficients.
    for i,j,l in product(BASIS,repeat=3):
        value = [sum(n[i][j][k]*A[k][l][b] for k in BASIS) for b in range(degree)]
        assert multiply(A[i][l],A[j][l]) == multiply(A[0][l],value)
    for i,j in product(BASIS,repeat=2):
        dot = [sum(multiply(A[i][l],A[j][l])[b] for l in BASIS) for b in range(degree)]
        assert any(dot) == (i == j)
    assert all(any(v) for v in A[0])


def check_g2_characters(n):
    weights = [(0,0), (1,0), (2,0), (0,1), (3,0), (1,1)]
    def alternant(lam,mu):
        orbit = {}
        todo = [(lam[0]+1,lam[1]+1,1)]
        while todo:
            a,b,sign = todo.pop()
            if (a,b) in orbit:
                assert orbit[a,b] == sign
                continue
            orbit[a,b] = sign
            todo.extend([(-a,b+a,-sign),(a+3*b,-b,-sign)])
        assert len(orbit) == 12
        c,d = mu[0]+1,mu[1]+1
        poly = [0]*21
        for (a,b),sign in orbit.items():
            poly[(2*a*c+3*(a*d+b*c)+6*b*d)%21] += sign
        return poly

    alternants = [[alternant(lam,mu) for mu in weights] for lam in weights]
    verify_alternant_characters(n, alternants, 21, [1,-1,0,1,-1,0,1,0,-1,1,0,-1,1])


def check_d4_characters(n):
    # Root-lattice integrable highest weights at level 3, arranged in the
    # D10 order 1,f(2),f(4),f(6),P,Q. Long roots have squared length two.
    labels = [(0,0,0,0), (0,0,0,2), (0,1,0,0), (1,0,1,1), (0,0,2,0), (2,0,0,0)]
    shifted = []
    for a,b,c,d in labels:
        h = (c+d)//2
        x = (a+b+h,b+h,h,(d-c)//2)
        assert (c+d)%2 == sum(x)%2 == 0 and a+2*b+c+d <= 3
        shifted.append(tuple(z+t for z,t in zip(x,(3,2,1,0))))
    # The D4 Weyl group consists of signed permutations with an even
    # number of sign changes. Their determinant is the permutation sign.
    weyl = []
    for p in permutations(range(4)):
        det = (-1)**sum(p[i] > p[j] for j in range(4) for i in range(j))
        for eps in product((-1,1), repeat=4):
            if eps.count(-1)%2 == 0:
                weyl.append((p,eps,det))
    def alternant(x,y):
        poly = [0]*9
        for p, eps, det in weyl:
            exp = sum(x[i]*eps[i]*y[p[i]] for i in range(4)) % 9
            poly[exp] += det
        return poly
    alternants = [[alternant(x,y) for y in shifted] for x in shifted]
    verify_alternant_characters(n, alternants, 9, [1,0,0,1,0,0,1])


def check(new, initial):
    canonical = {canonical_tensor(r["N"]) for r in initial}
    assert len(canonical) == len(initial) == 32
    for r in new:
        n, dual = r["N"], r["dual"]
        assert len(n) == len(dual) == len(set(r["basis"])) == 6
        assert all(len(row) == 6 and all(len(col) == 6 for col in row) for row in n)
        assert all(type(v) == int and v >= 0 for row in n for col in row for v in col)
        for i, j, k in product(BASIS, repeat=3):
            assert n[0][i][j] == n[i][0][j] == int(i == j)
            assert dual[dual[i]] == i and n[i][j][0] == int(dual[i] == j)
            assert n[i][j][k] == n[j][i][k] == n[dual[j]][dual[i]][dual[k]]
            assert n[i][j][k] == n[dual[i]][k][j] == n[k][dual[j]][i]
            for l in BASIS:
                assert sum(n[i][j][a]*n[a][k][l] for a in BASIS) == sum(n[j][k][a]*n[i][a][l] for a in BASIS)
        assert adjoint_basis(n, dual) == r["adjoint_basis"] == list(BASIS)
        assert max(v for row in n for col in row for v in col) == r["maximum_multiplicity"]
        rep = canonical_tensor(n)
        assert rep not in canonical, r["name"]
        canonical.add(rep)
    one = lambda r: max(v for row in r["N"] for col in row for v in col) == 1
    assert sum(map(one, initial)) == 17
    assert {r["lpr_rank_six_entry"] for r in new if one(r)} == {23,27,34,37}
    assert sum(map(one, new)) == 4
    check_g2_characters(next(r["N"] for r in new if r["name"] == "G2 at level 3"))
    ad_d10 = next(r["N"] for r in new if r["name"] == "Ad(D10)")
    b2 = next(r["N"] for r in new if r["name"] == "Adjoint B2 at l=9")
    check_d4_characters(ad_d10)
    assert sorted(ad_d10[i][i][i] for i in BASIS) == [1,1,1,1,1,2]
    assert sorted(b2[i][i][i] for i in BASIS) == [0,0,0,1,1,2]
    return len(canonical)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="regenerate known_rank6_examples.json")
    args = parser.parse_args()
    expected = build()
    original = json.loads((HERE/"classified_rank6_tables.json").read_text(encoding="utf-8"))["rings"]
    if args.write:
        check(expected["rings"], original)
        # Keep the tensor readable: one 6x6 multiplication slice per line.
        def encode(x):
            return json.dumps(x, ensure_ascii=False, separators=(",",":"))
        with OUT.open("w", encoding="utf-8") as f:
            f.write("{\n")
            for key in ("rank", "scope", "convention"):
                f.write("  "+encode(key)+": "+encode(expected[key])+",\n")
            f.write('  "rings": [\n')
            for index, r in enumerate(expected["rings"]):
                fields = []
                for key, value in r.items():
                    encoded = encode(value) if key != "N" else "[\n"+",\n".join(
                        "        "+encode(layer) for layer in value)+"\n      ]"
                    fields.append("      "+encode(key)+": "+encoded)
                f.write("    {\n"+",\n".join(fields)+"\n    }")
                f.write(",\n" if index+1 < len(expected["rings"]) else "\n")
            f.write("  ]\n}\n")
    actual = json.loads(OUT.read_text(encoding="utf-8"))
    assert actual == expected
    total = check(actual["rings"], original)
    print(f"Verified {len(actual['rings'])} additional tables, full adjoint subrings and {total} pairwise distinct realized based rings.")


if __name__ == "__main__":
    main()
