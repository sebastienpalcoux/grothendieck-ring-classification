"""Check rank-three subrings and exponent prime support from rank-six tensors."""
from collections import defaultdict
from itertools import combinations, permutations
from pathlib import Path
import json

from sympy import Matrix, Poly, Rational, symbols, zeros

ROOT = Path(__file__).resolve().parents[2]
T = symbols("t")


def prototype(kind):
    tensor = [[[0] * 3 for _ in range(3)] for _ in range(3)]
    for i in range(3):
        tensor[0][i][i] = tensor[i][0][i] = 1
    if kind == "C3":
        square1, mixed, square2 = [0, 0, 1], [1, 0, 0], [0, 1, 0]
    elif kind == "Ad(SU(2)5)":
        square1, mixed, square2 = [1, 1, 1], [0, 1, 1], [1, 1, 0]
    else:
        multiplicity = {"Ising": 0, "Rep(S3)": 1, "half-E6": 2}[kind]
        square1, mixed, square2 = [1, 0, 0], [0, 0, 1], [1, 1, multiplicity]
    tensor[1][1], tensor[1][2], tensor[2][1], tensor[2][2] = square1, mixed, mixed, square2
    return tensor


def read_subring(tensor, pair, prototypes):
    subset = (0, *pair)
    for i in subset:
        if not any(tensor[i][j][0] for j in subset):
            return None
        if any(tensor[i][j][k] for j in subset for k in range(6) if k not in subset):
            return None
    matches = set()
    for ordering in permutations(pair):
        basis = (0, *ordering)
        restricted = [[[tensor[i][j][k] for k in basis] for j in basis] for i in basis]
        matches.update(kind for kind, model in prototypes.items() if restricted == model)
    assert len(matches) == 1, (pair, matches)
    return matches.pop()


def main():
    models = json.loads((ROOT / "census/rank6_models.json").read_text())["rings"]
    counts = {"C3": 4, "Ising": 8, "Rep(S3)": 6, "half-E6": 9, "Ad(SU(2)5)": 2}
    prototypes = {kind: prototype(kind) for kind in counts}
    groups = defaultdict(set)
    odd = set()
    data = []
    dimensions = {}
    casimir_polynomials = {}
    for model in models:
        name = model["atlas_id"] or model["model_tex"]
        tensor = model["N"]
        mats = [Matrix(a) for a in tensor]
        casimir = sum((a * a.T for a in mats), zeros(6))
        commutative = all(tensor[i][j] == tensor[j][i] for i in range(6) for j in range(i))
        divisor = 1 if commutative else 16
        product, remainder = divmod(int(casimir.det()), divisor)
        assert remainder == 0 and product > 0
        if product % 2:
            odd.add(name)
        mu = max(n for a in tensor for b in a for n in b)
        assert mu == model["maximum_multiplicity"]
        poly = Poly(casimir.charpoly(T).as_expr(), T)
        (lo, hi), _ = poly.intervals(eps=Rational(1, 10**12))[-1]
        dimensions[name] = (lo, hi, mu)
        casimir_polynomials[name] = poly
        subrings = []
        for pair in combinations(range(1, 6), 2):
            kind = read_subring(tensor, pair, prototypes)
            if kind is not None:
                groups[kind].add(name)
                subrings.append({"basis": [0, *pair], "type": kind})
        data.append({"model": name, "commutative": commutative, "casimir_determinant": int(casimir.det()),
                     "weighted_product_of_formal_codegrees": product, "rank_three_subrings": subrings})
    assert len(models) == len(dimensions) == 61
    assert {k: len(v) for k, v in groups.items()} == counts
    union = set.union(*groups.values())
    assert len(union) == 27
    for a, b in combinations(counts, 2):
        expected = {"R6_2_14", "R6_2_75"} if {a, b} == {"Ising", "half-E6"} else set()
        assert groups[a] & groups[b] == expected
    assert groups["Rep(S3)"] == {"R6_1_4", "R6_1_21", "R6_1_30", "R6_1_32", "R6_1_37", "R6_3_141"}
    half = next(r["model_tex"] for r in models if r["maximum_multiplicity"] == 16)
    assert groups["half-E6"] == {half, "R6_2_2", "R6_2_14", "R6_2_40", "R6_2_53",
                                  "R6_2_75", "R6_2_97", "R6_2_127", "R6_4_322"}
    assert odd == {"R6_1_11", "R6_1_15", "R6_5_17", "R6_2_144", "R6_2_143", "R6_2_124",
                   "R6_2_140", "R6_7_2274", "R6_4_629", "R6_1_38", "R6_1_34"}
    for group, winner, maxmu in [(union, half, 16), (groups["half-E6"], half, 16),
                                  (groups["Rep(S3)"], "R6_3_141", 3), (odd, "R6_7_2274", 7)]:
        lo, hi, mu = dimensions[winner]
        for m in group:
            mlo, mhi, _ = dimensions[m]
            if mhi < lo or m == winner:
                continue
            assert (mlo, mhi) == (lo, hi)
            common = casimir_polynomials[winner].gcd(casimir_polynomials[m])
            if lo == hi:
                assert common.eval(lo) == 0
            else:
                assert common.count_roots(lo, hi) == 1
        assert mu == maxmu == max(dimensions[m][2] for m in group)
    assert dimensions["R6_3_141"][:2] == (60, 60)
    print(json.dumps({"model_count": len(models), "triples_checked": 610, "rank_three_counts": counts,
                      "distinct_ambient_rings": len(union), "odd_exponent_models": sorted(odd),
                      "models": data}, indent=2))


if __name__ == "__main__":
    main()
