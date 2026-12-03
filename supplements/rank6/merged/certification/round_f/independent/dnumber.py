"""Check d-numbers by taking the norm-normalized power of each algebraic integer."""
import gzip
import hashlib
import json
from fractions import Fraction
from functools import lru_cache
from pathlib import Path

import numpy as np
from sympy.polys.densearith import dup_rem
from sympy.polys.domains import ZZ
from sympy.polys.factortools import dup_zz_factor

BOOK = Path(__file__).resolve().parents[3]


def require(condition, message):
    if not condition:
        raise ValueError(message)


def load_census():
    with gzip.open(BOOK / "census/census_through9.json.gz", "rt") as stream:
        rows = json.load(stream)
    with gzip.open(BOOK / "certification/inherited/decisions_through9_20261029.json.gz", "rt") as stream:
        decisions = json.load(stream)
    ledger = {record["id"]: record for record in decisions}
    require(len(rows) == len(decisions) == len(ledger) == 25_421, "census cardinalities")
    require({row["id"] for row in rows} == ledger.keys(), "census and ledger ID sets")
    return rows, ledger


def id_digest(ids):
    return hashlib.sha256("".join(f"{name}\n" for name in sorted(ids)).encode()).hexdigest()


def characteristic(matrix):
    """Recover the characteristic coefficients from traces by Newton's identities."""
    size = matrix.shape[0]
    power = matrix
    traces = [int(np.trace(power))]
    for _ in range(2, size + 1):
        power = power @ matrix
        traces.append(int(np.trace(power)))
    coeffs = [1]
    for degree in range(1, size + 1):
        numerator = -sum(c * s for c, s in zip(coeffs, reversed(traces[:degree])))
        coefficient, remainder = divmod(numerator, degree)
        require(remainder == 0, "Newton identity did not produce an integer")
        coeffs.append(coefficient)
    return coeffs


@lru_cache(None)
def irreducible_factors(coeffs):
    unit, factors = dup_zz_factor(list(coeffs), ZZ)
    require(unit == 1, "expected a monic polynomial")
    return tuple(tuple(factor) for factor, _ in factors)


@lru_cache(None)
def is_dnumber(factor):
    """alpha is a d-number exactly when alpha**d / N(alpha) is an algebraic unit."""
    degree = len(factor) - 1
    require(degree > 0 and factor[0] == 1 and factor[-1] != 0, "invalid minimal polynomial")
    companion = np.zeros((degree, degree), dtype=object)
    for i in range(degree - 1):
        companion[i + 1, i] = 1
    companion[:, -1] = [-a for a in reversed(factor[1:])]
    coeffs = characteristic(np.linalg.matrix_power(companion, degree))
    norm = (-1) ** degree * factor[-1]
    require(abs(coeffs[-1]) == abs(norm) ** degree, "unexpected norm")
    # The last scaled coefficient has absolute value one, so integrality implies invertibility.
    return all(Fraction(c, norm ** j).denominator == 1 for j, c in enumerate(coeffs))


def excluded_by_dnumber(rows, ledger):
    excluded = set()
    for row in rows:
        name = row["id"]
        table = np.asarray(row["N"], dtype=object)
        casimir_coeffs = table[np.arange(len(table)), row["dual"], :].sum(axis=0)
        regular_casimir = np.tensordot(casimir_coeffs, table, axes=(0, 0))
        polynomial = characteristic(regular_casimir)
        certificate = ledger[name].get("certificate", {})
        if certificate.get("kind") == "dnumber":
            factor = tuple(map(int, certificate["factor"]))
            require(irreducible_factors(factor) == (factor,), f"{name}: reducible witness")
            require(not dup_rem(polynomial, list(factor), ZZ), f"{name}: unrelated witness")
            require(not is_dnumber(factor), f"{name}: witness is a d-number")
            excluded.add(name)
        elif any(not is_dnumber(factor) for factor in irreducible_factors(tuple(polynomial))):
            excluded.add(name)
    require(len(excluded) == 23_811, "d-number count")
    require(all(ledger[name]["status"] == "excluded" for name in excluded), "ledger disagreement")
    return excluded


if __name__ == "__main__":
    rows, ledger = load_census()
    excluded = excluded_by_dnumber(rows, ledger)
    print(f"Passed: {len(rows):,} tensors checked; {len(excluded):,} d-number exclusions.")
    print(f"SHA-256 of sorted, newline-delimited excluded IDs: {id_digest(excluded)}")
