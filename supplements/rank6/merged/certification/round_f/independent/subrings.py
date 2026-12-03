"""Independently reconstruct proper based subrings and compare the full union by ID."""
import argparse
import hashlib
import json
import sys
from collections import Counter
from functools import lru_cache
from itertools import combinations, permutations
from pathlib import Path
from random import Random

import numpy as np
from sympy import Matrix, Poly, QQ, resultant, symbols

from dnumber import excluded_by_dnumber, id_digest, load_census, require

ROUND = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROUND))
import verify_census as primary

X, Y = symbols("x y")


def labelled_copies(table):
    for tail in permutations(range(1, len(table))):
        order = (0, *tail)
        yield bytes(table[i][j][k] for i in order for j in order for k in order)


def rank_three(k, ell, m, n):
    return [
        [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
        [[0, 1, 0], [1, m, k], [0, k, ell]],
        [[0, 0, 1], [0, k, ell], [1, ell, n]],
    ]


def lower_rank_models(repository):
    tables = {
        2: [[[[1, 0], [0, 1]], [[0, 1], [1, m]]] for m in (0, 1)],
        3: [[[[int((i + j) % 3 == k) for k in range(3)]
              for j in range(3)] for i in range(3)]],
    }
    parameters = [(1, 0, 0, 0), (1, 0, 1, 0), (1, 0, 2, 0), (1, 1, 1, 0)]
    tables[3].extend(rank_three(*p) for p in parameters)
    sources = [
        (4, "models", "matrices", "06eb63c6fadf9400e4803e3311ce362a778dfcce0c309a3dce6153f73def6a84"),
        (5, "positive_models", "tensor", "fca348e464b3150d9015b4d125f28efd84c9e6093ed3152a2be181bff52bfc96"),
    ]
    for rank, filename, field, digest in sources:
        data = (repository / f"supplements/rank{rank}/data/{filename}.json").read_bytes()
        require(hashlib.sha256(data).hexdigest() == digest, f"rank-{rank} source hash")
        tables[rank] = [record[field] for record in json.loads(data)]
    labelled = {}
    original = primary.small_models()
    for rank, expected in [(2, 2), (3, 5), (4, 15), (5, 17)]:
        classes = [set(labelled_copies(t)) for t in tables[rank]]
        representatives = {min(copies) for copies in classes}
        require(len(representatives) == expected, f"rank-{rank} class count")
        require(representatives == original[rank], f"rank-{rank} source and packaged models")
        labelled[rank] = set.union(*classes)
    return labelled, original


def tested_subsets():
    subsets = []
    for rank in range(2, 6):
        for tail in combinations(range(1, 6), rank - 1):
            basis = (0, *tail)
            outside = tuple(a for a in range(6) if a not in basis)
            subsets.append((basis, tail, outside))
    return subsets


def first_witness(table, duals, subsets, labelled):
    for basis, tail, outside in subsets:
        if any(duals[a] in outside for a in tail):
            continue
        if any(table[i][j][k] for i in tail for j in tail for k in outside):
            continue
        restricted = bytes(table[i][j][k] for i in basis for j in basis for k in basis)
        if restricted not in labelled[len(basis)]:
            return len(basis)
    return 0


@lru_cache(None)
def integral_conjugate_ratios(coeffs):
    f = Poly.from_list(coeffs, X, domain=QQ).as_expr()
    # The roots of this resultant are the ratios between every pair of conjugates.
    polynomial = Poly(resultant(f.subs(X, Y), f.subs(X, X * Y), Y), X, domain=QQ).monic()
    return all(c.q == 1 for c in polynomial.all_coeffs())


def has_bad_factor(polynomial):
    return any(not integral_conjugate_ratios(tuple(f.all_coeffs()))
               for f, _ in polynomial.factor_list()[1])


def check_sample(row, randomizer, primary_models):
    table = row["N"]
    duals = row["dual"]
    casimir = Matrix(6, 6, lambda j, k: sum(
        table[a][duals[a]][u] * table[u][j][k] for a in range(6) for u in range(6)))
    tensor = np.asarray(table)
    require(np.array_equal(np.array(casimir), (tensor @ tensor.transpose(0, 2, 1)).sum(axis=0)),
            "sample Casimir coefficients")
    polynomial = casimir.charpoly(X).as_poly()
    bad = has_bad_factor(polynomial)
    require(bad == primary.bad_codegree(tuple(map(int, casimir))), "sample conjugate ratios")

    order = (0, *randomizer.sample(range(1, 6), 5))
    inverse = {old: new for new, old in enumerate(order)}
    permuted = tensor[np.ix_(order, order, order)]
    new_duals = [inverse[duals[a]] for a in order]
    primary.validate(permuted, dict(row, dual=new_duals))
    require(primary.canonical(permuted) == primary.canonical(tensor), "sample canonical form")
    require(primary.subring_witness(permuted, new_duals, primary_models) ==
            primary.subring_witness(tensor, duals, primary_models), "sample witness rank")

    if not row["commutative"]:
        # Commutators belong to the unique two-dimensional representation's matrix block.
        commutator = next(Matrix([table[a][b][j] - table[b][a][j] for j in range(6)])
                          for a in range(6) for b in range(6) if table[a][b] != table[b][a])
        i = next(i for i, v in enumerate(commutator) if v)
        eigenvalue = (casimir * commutator)[i] / commutator[i]
        require(eigenvalue.is_Integer and eigenvalue % 2 == 0 and
                casimir * commutator == eigenvalue * commutator, "matrix block eigenvalue")
        scalar = polynomial.exquo(Poly((X - eigenvalue) ** 4, X))
        codegrees = scalar * Poly(X - eigenvalue / 2, X)
        require(scalar.degree() == 2 and has_bad_factor(codegrees) == bad, "true formal codegrees")
    return bad


def negative_controls(rows, ledger, labelled, repository):
    non_dnumber = Matrix.diag(Matrix([[3, 2], [2, 2]]), Matrix.eye(4))
    for matrix, expected in [(non_dnumber, True), (Matrix.diag(2, 3, 4, 5, 6, 7), False)]:
        require(has_bad_factor(matrix.charpoly(X).as_poly()) == expected, "quadratic control")
        require(has_bad_factor((2 * matrix).charpoly(X).as_poly()) == expected, "scaling control")
        require(primary.bad_codegree(tuple(map(int, matrix))) == expected, "primary d-number control")

    broken = np.array(rows[0]["N"])
    broken[0, 0, 0] = 0
    try:
        primary.validate(broken, rows[0])
    except ValueError as error:
        require(str(error) == "unit", "unexpected broken-unit diagnostic")
    else:
        raise ValueError("accepted broken unit")
    require(min(labelled_copies(rank_three(1, 0, 3, 0))) not in labelled[3],
            "rank-three near-group level three")

    sys.path.insert(0, str(repository / "supplements/rank6"))
    from verify import worker
    selected = {row["id"]: row for row in rows if row["id"] in
                {"R6_1_8", "R6_1_16", "R6_1_31", "R6_2_119", "R6_3_227"}}
    cases = [
        ("R6_1_8", {}, None),
        ("R6_1_8", {"j": 2}, "divisibility holds"),
        ("R6_1_8", {"factor": ["1", "0", "-7"]}, "unrelated factor"),
        ("R6_1_8", {"kind": "unknown_probe"}, "unknown extension certificate"),
        ("R6_1_16", {"nodes": 99}, "incorrect module search record nodes"),
        ("R6_1_31", {"indices": [0] * 9}, "spectrum not empty"),
        ("R6_2_119", {"object": 0}, "bad object index"),
        ("R6_3_227", {"polynomial": ["1", "0", "-7"]}, "invalid irreducible factor"),
    ]
    for name, mutation, error in cases:
        certificate = dict(ledger[name]["certificate"], **mutation)
        result = worker((selected[name], certificate))
        require(result["passed"] == (error is None) and result.get("error") == error,
                f"{name}: unexpected control outcome {result}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository", type=Path, required=True, help="classification checkout")
    repository = parser.parse_args().repository.resolve()
    rows, ledger = load_census()
    labelled, primary_models = lower_rank_models(repository)
    subsets = tested_subsets()
    randomizer = Random(80221)
    sample = set(randomizer.sample(range(len(rows)), 150))
    by_rank = Counter()
    excluded = set()
    noncommutative = set()
    for index, row in enumerate(rows):
        witness = first_witness(row["N"], row["dual"], subsets, labelled)
        if witness:
            by_rank[witness] += 1
            excluded.add(row["id"])
        if index in sample or not row["commutative"]:
            bad = check_sample(row, randomizer, primary_models)
            if not row["commutative"]:
                noncommutative.add(row["id"])
                require(not bad and not witness, "unexpected noncommutative obstruction")
    require(len(noncommutative) == 14, "noncommutative inventory")
    report = json.loads((ROUND / "census_fresh.json").read_text())
    require({str(k): v for k, v in by_rank.items()} == report["first_subring_witness_by_rank"],
            "witness rank counts")
    dnumbers = excluded_by_dnumber(rows, ledger)
    union = dnumbers | excluded
    historical = {name for name, decision in ledger.items() if decision["status"] == "excluded"}
    residual = set(report["other_excluded_ids"])
    require(union <= historical and historical - union == residual, "full excluded ID union")
    require((len(dnumbers), len(excluded), len(dnumbers & excluded), len(union), len(residual))
            == (23_811, 2_512, 2_183, 24_140, 1_222), "coverage counts")
    negative_controls(rows, ledger, labelled, repository)
    print("Passed: 2, 5, 15, 17 lower-rank model classes checked against their sources.")
    print(f"All {len(rows):,} tensors: {len(excluded):,} proper-subring exclusions; "
          f"first witness counts by rank: {dict(sorted(by_rank.items()))}.")
    print(f"ID sets: {len(dnumbers):,} d-number; {len(dnumbers & excluded):,} overlap; "
          f"{len(union):,} union; {len(residual):,} residual.")
    print(f"Union SHA-256 (sorted, newline-delimited IDs): {id_digest(union)}")
    print("Conjugate-ratio and relabelling tests passed on the 150-element sample and all 14 "
          "noncommutative tensors. Neither uniform obstruction excluded any of the 14.")
    print("Negative controls passed for tensor units, lower-rank models, d-numbers and worker certificates.")


if __name__ == "__main__":
    main()
