"""Compare the rank-29 certificate with the neutral condensation of HS4.

Run: python tang_comparison.py modular_datum.json
Regenerate the reduced data from Appendix A of Tang's paper by adding
--pdf tang.pdf. That option requires the pdftotext command (Poppler).
For the exact PDF URL, edition fingerprint and Fourier ordering, see the JSON.
Only the computed restriction to local orbit sums is included in this package.
"""
import argparse
from hashlib import sha256
from collections import Counter
from itertools import combinations_with_replacement
from pathlib import Path
import json
import re
import subprocess
from zipfile import ZipFile

from modular_datum import SQRT5, add, constant, entry, inverse_weight, mul, root, scale

HERE = Path(__file__).resolve().parent


def multiple(k, pair):
    return [k * x for x in pair]


def orbit_reduction(pdf):
    """Read Tang's printed dictionary, twists and HS4 rows in Fourier order."""
    printed = subprocess.check_output(
        ["pdftotext", "-layout", str(pdf), "-"], encoding="utf-8"
    )
    appendix = printed.rsplit("Appendix A. The complete Fourier block and labels", 1)[1]
    dictionary, tail = appendix.split("Let θ", 1)
    lookup = {}
    for line in dictionary.splitlines():
        fields = line.split()
        if len(fields) == 15 and fields[1].lstrip("-").isdigit():
            for code, a, b in zip(fields[::3], fields[1::3], fields[2::3]):
                lookup[code] = [int(a), int(b)]
    assert len(lookup) == 65
    twist_text = re.search(r"t74\s*\)\s*=\s*\(([^)]+)\)", tail)[1]
    twists = [int(n) for n in twist_text.split(",")]
    encoded = re.findall(r"^\s*(\d\d)\s+([a-zA-Z0-9@#$]{74})\s*$", appendix, re.M)
    assert len(twists) == len(encoded) == 74
    assert [int(i) for i, _ in encoded] == list(range(1, 75))
    rows = [[lookup[c] for c in row] for _, row in encoded]
    assert all(tuple(row) == col for row, col in zip(rows, zip(*rows)))
    # The paper uses the Hopf link without an input dual. F^2 = I proves that
    # all 74 inputs are self-dual. The dictionary gives 120F in (1,sqrt(5)).
    # Pair the matrix with the twist vector in the same published label order.
    phases = {k: root(k) for k in range(60)}
    radical_phases = {k: mul(SQRT5, value) for k, value in phases.items()}
    for i, j in combinations_with_replacement(range(74), 2):
        by_twist = {}
        for (a, b), (c, d), k in zip(rows[i], rows[j], twists):
            x, y = by_twist.get(k, (0, 0))
            by_twist[k] = x + a*c + 5*b*d, y + a*d + b*c
        square = tuple(map(sum, zip(*by_twist.values())))
        assert square == (120**2 * (i == j), 0)
        lhs = add(*(add(scale(x, phases[k]), scale(y, radical_phases[k]))
                    for k, (x, y) in by_twist.items()))
        k = (-twists[i] - twists[j]) % 60
        a, b = rows[i][j]
        rhs = add(scale(120*a, phases[k]), scale(120*b, radical_phases[k]))
        assert lhs == rhs
    vacuum = 8  # Tang, Appendix A, one-based Fourier label 9.
    boson, = [i for i, d in enumerate(rows[vacuum])
              if i != vacuum and d == rows[vacuum][vacuum]]
    assert boson == 28 and twists[boson] == 0
    signs = [1 if q == p else -1 for q, p in zip(rows[vacuum], rows[boson])]
    assert [multiple(sign, q) for sign, q in zip(signs, rows[vacuum])] == rows[boson]
    permutation = [rows.index([multiple(sign, q) for sign, q in zip(signs, row)])
                   for row in rows]
    local = [sorted({i, permutation[i]}) for i in range(74)
             if i <= permutation[i] and signs[i] == 1]
    assert Counter(map(len, local)) == {1: 6, 2: 17}
    assert all(len({twists[i] for i in orb}) == 1 for orb in local)
    return {
        "fourier_orbits": [[i + 1 for i in orb] for orb in local],
        "twist_exponents": [twists[orb[0]] for orb in local],
        "normalized_dimensions": [multiple(len(orb), rows[vacuum][orb[0]]) for orb in local],
        "restricted_columns": [
            [multiple(len(right), rows[left[0]][right[0]]) for right in local]
            for left in local
        ],
    }


def check_indicators(reduction):
    """Determine each local second indicator from the common orbit sums alone."""
    def quadratic(pair):
        a, b = pair
        return add(constant(a), scale(b, SQRT5))

    dimensions = reduction["normalized_dimensions"]  # 120 q_O
    restricted = reduction["restricted_columns"]     # 120 times each orbit sum
    exponents = reduction["twist_exponents"]
    total = constant(0)
    weights = []
    for j, orbit in enumerate(reduction["fourier_orbits"]):
        # v = (S T^2 S)_{0y} is constant for y lying over orbit j.
        terms = [mul(quadratic(d), quadratic(row[j])) for d, row in zip(dimensions, restricted)]
        positive = add(*(mul(r, root(2*t)) for r, t in zip(terms, exponents)))
        negative = add(*(mul(r, root(-2*t)) for r, t in zip(terms, exponents)))
        a, b = dimensions[j]
        assert (a-b) % 2 == 0
        reciprocal = inverse_weight(((a-b)//2, b, 0))
        weight = mul(mul(positive, negative), reciprocal)
        weights.append(weight)  # 120**4 times |v_y|**2/q_y.
        total = add(total, scale(2//len(orbit), mul(weight, weight)))
    assert total == constant(17 * 120**8)  # Independent fourth-moment count.
    for j, orbit in enumerate(reduction["fourier_orbits"]):
        # The orbit sums supplied by Tang are real, so conjugation fixes them.
        indicator = add(*(mul(quadratic(row[j]), weight)
                          for row, weight in zip(restricted, weights)))
        assert indicator == constant(120**5 * int(len(orbit) == 2))


def check_datum(datum, reduction):
    """Check both real coordinates and cancellation of all imaginary coordinates."""
    lower, keys = datum["lower_triangle"], datum["entry_key"]
    dual, twist = datum["dual"], datum["twist_exponents"]

    def coords(i, j):
        a, b, w = keys[lower[max(i, j)][min(i, j)]]
        # In the certificate 60S=a+b*phi+u_w. Here real pairs encode 120S.
        return [2*a + b, b], w

    def signature(group):
        i = group[0]
        return (len(group), twist[i], tuple(coords(0, i)[0]))

    groups = [sorted({i, j}) for i, j in enumerate(dual) if i <= j]
    by_signature = {signature(group): group for group in groups}
    assert len(by_signature) == len(groups) == 23
    assert len({(k, q) for _, k, q in by_signature}) == 23
    matched = []
    for orb, k, d in zip(reduction["fourier_orbits"], reduction["twist_exponents"],
                         reduction["normalized_dimensions"], strict=True):
        matched.append(by_signature[(2 // len(orb), k, tuple(d))])
    assert len({tuple(group) for group in matched}) == 23
    # The dimensions and twists suffice for the recognition theorem. The two
    # rational rows give additional direct checks of the explicit reconstruction.
    # Each is a singleton over a two-element ambient orbit.
    b_index, c_index = matched.index([2]), matched.index([3])
    assert reduction["fourier_orbits"][b_index] == [2, 25]
    assert reduction["fourier_orbits"][c_index] == [1, 6]
    for j, group in enumerate(matched):
        p, h, v, z = datum["restriction"][group[0]]
        assert reduction["restricted_columns"][b_index][j] == [30 * (p + v - z), 0]
        assert reduction["restricted_columns"][c_index][j] == [24 * (p - h + v + 3*z), 0]
    print("Fourier row 2 recovers the B column; row 1 also agrees with the C column.")
    for i, left in enumerate(matched):
        for j, right in enumerate(matched):
            for v in right:
                values = [coords(u, v) for u in left]
                actual = [sum(coord[k] for coord, _ in values) for k in range(2)]
                assert actual == reduction["restricted_columns"][i][j]
                # The three possible signed imaginary generators are the u_w of the certificate.
                for w in (1, 2, 3):
                    assert sum(z == w for _, z in values) == sum(z == -w for _, z in values)
    check_indicators(reduction)
    print("The Fourier orbit sums recover every second indicator: 17 positive and 12 zero.")
    print("17 ordinary lifts and six split doublets; all twists and dimensions agree.")
    print("All 529 orbit-summed entries of S agree exactly.")


def check_direct_tube(datum, source_zip):
    """Compare the rank-29 tube data in Tang's supplement, in the cyclotomic power basis."""
    with ZipFile(source_zip) as archive:
        def read(suffix):
            name, = [name for name in archive.namelist() if name.endswith("/" + suffix)]
            return archive.read(name)

        raw = read("computations/a3_modular_exact_reconstruction.json")
        certificate = json.loads(read("fourier74_agent/a3_S_exact_certificate.json"))
        primitive = json.loads(read("computations/a3_exact_primitives_29.json"))
    assert certificate["result"] == "EXACT_EQUALITY_FROM_CERTIFIED_BALLS_AND_CYCLOTOMIC_NORM"
    assert certificate["rank"] == 29 and certificate["entries_certified"] == 29**2
    assert certificate["all_actual_entry_errors_strictly_below_threshold"]
    assert certificate["all_twist_labels_agree"]
    assert sha256(raw).hexdigest() == certificate["input_sha256"]["target"]
    external = json.loads(raw)
    assert external["denominator"] == 60 and external["rank"] == 29
    assert external["minimal_polynomial"] == "z**16 + z**14 - z**10 - z**8 - z**6 + z**2 + 1"
    assert external["T_exponents_mod60"] == primitive["twist_exponents_mod60"]
    # Map our vacuum-first labels to the independent tube ordering (both zero-based).
    permutation = (0, 27, 25, 28, 26, 5, 11, 4, 10, 3, 18, 1, 19, 2, 20,
                   12, 17, 13, 16, 23, 24, 8, 15, 22, 6, 7, 21, 9, 14)
    assert sorted(permutation) == list(range(29))
    global_dimension = add(constant(540), scale(240, SQRT5))
    for i, a in enumerate(permutation):
        # Tang's primitive file expands over two successive quadratic extensions
        # of Q(zeta_60). Each dimension lies in the cyclotomic base field.
        ((dimension, coeff_b), (coeff_c, coeff_bc)) = primitive["dimension_coefficients"][a]
        assert all(not any(map(int, coeff)) for coeff in (coeff_b, coeff_c, coeff_bc))
        vacuum_numerator = entry(datum["entry_key"][datum["lower_triangle"][i][0]])
        assert scale(60, tuple(map(int, dimension))) == mul(global_dimension, vacuum_numerator)
        assert datum["twist_exponents"][i] == primitive["twist_exponents_mod60"][a]
        assert permutation[datum["dual"][i]] == external["duality_permutation_0based"][a]
        for j, b in enumerate(permutation):
            key = datum["lower_triangle"][max(i, j)][min(i, j)]
            assert entry(datum["entry_key"][key]) == tuple(external["cyclotomic_numerators"][a][b])
    print("All 29 dimensions and twists agree with Tang's exact primitive tube data.")
    print("Tang's direct rank-29 tube data agree on all 841 entries of S, all twists and all duals.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("datum", type=Path, help="path to the rank-29 modular_datum.json")
    parser.add_argument("--pdf", type=Path, help="Tang's paper including the tables in Appendix A")
    parser.add_argument("--source-zip", type=Path, help="ZIP of Tang's supplementary project containing the rank-29 tube data")
    args = parser.parse_args()
    stored = json.loads((HERE / "h4_orbits.json").read_text())["data"]
    if args.pdf:
        assert orbit_reduction(args.pdf) == stored
        print("Reconstructed the neutral orbit restriction from Tang's Appendix A.")
    datum = json.loads(args.datum.read_text())
    check_datum(datum, stored)
    if args.source_zip:
        check_direct_tube(datum, args.source_zip)
