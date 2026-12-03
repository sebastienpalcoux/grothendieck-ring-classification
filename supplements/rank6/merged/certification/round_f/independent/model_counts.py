"""Independently recover the rank-six statistics using Casimir elements and Sturm sequences."""
from collections import Counter, defaultdict
from functools import cache
import json
from pathlib import Path

from sympy import Matrix, Poly, Rational, factorint, symbols


X = symbols("x")
HERE = Path(__file__).resolve().parent
RELEASE = HERE.parents[2]
KLEIN_POLYNOMIAL = (1, -144, 576)


@cache
def sturm_sequence(coefficients):
    return Poly.from_list(coefficients, X).sturm()


def variations(coefficients, endpoint):
    signs = []
    for polynomial in sturm_sequence(coefficients):
        value = polynomial.eval(endpoint)
        if value:
            signs.append(1 if value > 0 else -1)
    return sum(a != b for a, b in zip(signs, signs[1:]))


@cache
def largest_root_interval(coefficients):
    """Return rational endpoints enclosing the largest positive root."""
    if len(coefficients) == 2:
        root = Rational(-coefficients[1], coefficients[0])
        assert root > 0
        return root, root

    left = Rational(0)
    right = 1 + max(abs(c) for c in coefficients[1:])
    right_variations = variations(coefficients, right)
    assert variations(coefficients, left) > right_variations
    for _ in range(55):
        midpoint = (left + right) / 2
        if variations(coefficients, midpoint) > right_variations:
            left = midpoint
        else:
            right = midpoint
    return left, right


def formal_codegree_factors(tensor, casimir, characteristic):
    """Recover the codegrees on irreducible modules from regular Casimir eigenvalues."""
    for i in range(6):
        for j in range(i):
            if tensor[i][j] == tensor[j][i]:
                continue
            # Every commutator lies in the unique 2-by-2 simple block.
            difference = Matrix(tensor[i][j]) - Matrix(tensor[j][i])
            position = next(k for k in range(6) if difference[k])
            image = casimir * difference
            eigenvalue = image[position] / difference[position]
            assert image == eigenvalue * difference
            # On the four-dimensional regular block the Casimir eigenvalue
            # is twice the formal codegree of its irreducible module.
            scalar_part = characteristic.exquo(Poly((X - eigenvalue) ** 4, X))
            return scalar_part.factor_list()[1] + [(Poly(X - eigenvalue / 2, X), 1)]
    return characteristic.factor_list()[1]


def quadratic_discriminant(factor):
    assert factor.degree() == 2 and factor.LC() == 1
    _, linear, constant = factor.all_coeffs()
    radical = 1
    for prime, power in factorint(linear**2 - 4 * constant).items():
        if power % 2:
            radical *= prime
    return radical if radical % 4 == 1 else 4 * radical


def counts():
    records = json.loads((RELEASE / "census/rank6_models.json").read_text())["rings"]
    assert len(records) == 61
    duality = defaultdict(Counter)
    fields = Counter()
    models = {}
    two_self_dual, without_four, golden = [], [], []
    windows = {"dimension through 303": [], "multiplicity through 9": [],
               "strict Klein window": []}
    klein_lower, klein_upper = largest_root_interval(KLEIN_POLYNOMIAL)

    for record in records:
        tensor = record["N"]
        name = record["atlas_id"] or "half-E6 extension"
        assert name not in models
        duals = []
        for row in tensor:
            unit_coefficients = [product[0] for product in row]
            assert sorted(unit_coefficients) == [0, 0, 0, 0, 0, 1], name
            duals.append(unit_coefficients.index(1))
        assert all(duals[j] == i for i, j in enumerate(duals)), name
        fixed = sum(i == j for i, j in enumerate(duals))

        # Construct sum_i b_i b_i^* in the based ring, then take its regular action.
        coefficients = [sum(tensor[i][duals[i]][j] for i in range(6)) for j in range(6)]
        casimir = sum((a * Matrix(matrix) for a, matrix in zip(coefficients, tensor)),
                      Matrix.zeros(6))
        assert casimir == casimir.T
        characteristic = casimir.charpoly(X).as_poly()
        factors = characteristic.factor_list()[1]
        intervals = [(largest_root_interval(tuple(f.all_coeffs())), f) for f, _ in factors]
        (lower, upper), perron = max(intervals, key=lambda item: item[0][0])
        assert all(f == perron or hi < lower for (_, hi), f in intervals), name

        degree = perron.degree()
        duality[str(degree)][str(fixed)] += 1
        maximum = max(value for matrix in tensor for row in matrix for value in row)
        assert maximum == record["maximum_multiplicity"], name
        models[name] = (lower, upper, maximum)
        if fixed == 2:
            two_self_dual.append(name)
        if degree == 2:
            disc = quadratic_discriminant(perron)
            fields[str(disc)] += 1
            codegrees = formal_codegree_factors(tensor, casimir, characteristic)
            pairs = sum(m for f, m in codegrees if f.degree() == 2)
            if disc == 5 and pairs == 1:
                golden.append(name)
            if all(f.eval(4) != 0 for f, _ in codegrees):
                without_four.append(name)

        if upper <= 303:
            windows["dimension through 303"].append(name)
        else:
            assert lower > 303, name
        if maximum <= 9:
            windows["multiplicity through 9"].append(name)
        if tuple(perron.all_coeffs()) != KLEIN_POLYNOMIAL:
            if upper < klein_lower:
                windows["strict Klein window"].append(name)
            else:
                assert lower > klein_upper, name

    bounds = {}
    for window, members in windows.items():
        winner = max(members, key=lambda name: models[name][0])
        assert all(name == winner or models[name][1] < models[winner][0] for name in members)
        maximum = max(models[name][2] for name in members)
        bounds[window] = {
            "rings": len(members), "dimension_winner": winner,
            "max_multiplicity": maximum,
            "multiplicity_winners": sorted(name for name in members if models[name][2] == maximum),
        }

    return {
        "duality_by_degree": dict(duality), "quadratic_field_counts": dict(fields),
        "two_self_dual": sorted(two_self_dual), "quadratic_without_four": sorted(without_four),
        "golden_single_pair": sorted(golden), "thresholds": bounds,
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    result = counts()
    expected = json.loads((HERE.parent / "models.json").read_text())
    assert result == expected, "Computed model statistics differ from models.json."
    print("All 61 tensors passed independent Casimir and Sturm checks.")
    print("Quadratic rings without codegree 4:", len(result["quadratic_without_four"]))
    print("Golden single-pair rings:", len(result["golden_single_pair"]))
    print("Rings with two self-dual simples:", len(result["two_self_dual"]))
    for label, row in sorted(result["thresholds"].items()):
        winners = ", ".join(row["multiplicity_winners"])
        print(f"{label}: {row['rings']} rings, largest dimension at {row['dimension_winner']}, "
              f"multiplicity {row['max_multiplicity']} at {winners}.")
