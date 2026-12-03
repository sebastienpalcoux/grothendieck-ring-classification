#!/usr/bin/env python3
"""Replay the 10^8 even-norm sextic calculation against the released certificate.

Usage: python3 sextic_full_replay.py /path/to/repository --workers 4
Keep sextic_forward.cpp alongside this file. Install Python 3, NumPy, SymPy
and a C++17 compiler supporting __int128 and undefined-behavior sanitization
(GNU g++ or Clang). The positional argument may also be the merged supplement,
its code directory or its classification subdirectory. No repository writes.

The published supplement supplies number-field arithmetic, trace bases, generator
searches for invariant ideals, and the 41-field interval sieve. This program
reconstructs the trace-one lattices, enumerates their vectors with a native
forward Schur-complement recursion, and checks exact norms and Fourier costs.
"""
import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from math import lcm
import os
from pathlib import Path
import subprocess
import sys
import tempfile

import sympy as sp


def classification_directory(root):
    for directory in (root, root / "classification", root / "code/classification",
                      root / "supplements/rank6/merged/code/classification"):
        if (directory / "fieldsolve_large.py").is_file() and (directory / "fieldsolve_counts.txt").is_file():
            return directory.resolve()
    raise ValueError(f"Could not find fieldsolve_large.py and fieldsolve_counts.txt under {root}")


def load_release(directory):
    sys.dont_write_bytecode = True
    sys.path.insert(0, str(directory))
    import fieldsolve_large
    return fieldsolve_large


def initialize_worker(directory, executable):
    global release, native
    release = load_release(directory)
    native = executable


def lattice(a, b, h):
    """Columns of P span gamma^{-1} times the codifferent in the integral basis."""
    _, galois, multiplication, trace, gram = release.data(a, b)
    generator = sp.eye(6)
    for prime, exponent in sp.factorint(h).items():
        generator *= prime ** (exponent // 3)
        if exponent % 3:
            e = (2 if a % prime == 0 else 1) * (3 if b % prime == 0 else 1)
            power = (exponent % 3) * e
            assert power % 3 == 0
            generator *= release.uniformizer(a, b, prime) ** (power // 3)
    assert abs(generator.det()) == h * h
    P = generator.inv() * gram.inv()
    if (a, b) == (13, 13):
        den = lcm(*(int(v.q) for v in P))
        rows = (den * P).applyfunc(int).T
        reduced, transform = rows.lll_transform()
        assert abs(transform.det()) == 1 and reduced == transform * rows
        P = reduced.T / den
    return P, galois, multiplication, trace, gram


def trace_hyperplane(P, trace, gram, square_bound):
    """Write the trace-one lattice as origin + basis*x with five free integers."""
    from sextic_odd import trace_basis
    t = trace * P
    den = lcm(*(int(v.q) for v in t))
    U, gcd_trace = trace_basis([int(den * v) for v in t])
    assert den % gcd_trace == 0 and abs(U.det()) == 1
    origin, basis = (den // gcd_trace) * U[:, 0], U[:, 1:]
    assert t * origin == sp.ones(1) and t * basis == sp.zeros(1, 5)
    metric = P.T * gram * P
    Q = basis.T * metric * basis
    center = -Q.inv() * basis.T * metric * origin
    budget = square_bound - (origin.T * metric * origin)[0] + (center.T * Q * center)[0]
    return origin, basis, Q, center, Fraction(budget)


def forward_squares(Q, center, budget):
    """Successive conditional minima give five squares in forward coordinate order."""
    forms = []
    for index in range(5):
        inv = Q[index:, index:].inv()
        coefficients = [(inv[0, :] * Q[index:, j])[0] for j in range(index)] + [sp.Integer(1)]
        offset = -sum(v * center[j] for j, v in enumerate(coefficients))
        den = lcm(*(int(v.q) for v in [offset, *coefficients]))
        earlier = [int(den * v) for v in coefficients[:-1]]
        weight = Fraction(1 / inv[0, 0]) / (den * den)
        forms.append((earlier, int(den * offset), den, weight))
    scale = lcm(budget.denominator, *(w.denominator for _, _, _, w in forms))
    output = [int(scale * budget)]
    for earlier, offset, den, weight in forms:
        output.extend([*earlier, offset, den, int(scale * weight)])
    # Integer square roots use a floating estimate corrected on both sides.
    # Intermediate and signed-overflow checks are enabled in the native executable.
    assert all(abs(n).bit_length() < 115 for n in output)
    return output


def residue_data(a, b, denominator, H, origin, basis, target):
    """Reduce the six field embeddings of H*(origin+basis*x) modulo four split primes."""
    output, prime_count = [], 0
    c = lcm(a, b)
    affine = H * origin.row_join(basis)
    for n in range(1, 100):
        q = c * n + 1
        if denominator % q == 0 or not sp.isprime(q):
            continue
        # split_forms verifies all six homomorphisms on every basis product.
        embeddings = sp.Matrix(release.split_forms(a, b, q).tolist()) * affine
        output.extend([q, target % q, *(int(v) % q for v in embeddings)])
        prime_count += 1
        if prime_count == 4:
            return output
    raise ArithmeticError(f"Fewer than four split primes for {(a, b)}")


def test_row(triple):
    a, b, h = triple
    c = lcm(a, b)
    P, g, multiplication, trace, gram = lattice(a, b, h)
    square_bound = (1 + sp.Rational(1, a) + sp.Rational(2, b) + sp.Rational(2, c)) / 6
    origin, basis, Q, center, budget = trace_hyperplane(P, trace, gram, square_bound)
    denominator = lcm(*(int(v.q) for v in P))
    H = P * denominator
    target = Fraction(denominator**6, a * b**2 * c**2 * h**2)
    assert target.denominator == 1
    target = int(target)
    data = forward_squares(Q, center, budget)
    data.extend(residue_data(a, b, denominator, H, origin, basis, target))
    result = subprocess.run([native], input=" ".join(map(str, data)), text=True,
                            check=True, stdout=subprocess.PIPE)
    counts, vectors = [0, 0, 0, 0], None
    witnesses = Counter()
    for line in result.stdout.splitlines():
        tag, *args = line.split()
        if tag == "count":
            assert vectors is None and len(args) == 1
            vectors = int(args[0])
            continue
        assert tag == "hit" and len(args) == 5
        x = H * (origin + basis * sp.Matrix(list(map(int, args))))
        mult = release.multiplication(multiplication, x)
        if mult.det() != target:
            continue
        counts[1] += 1
        if any(g**j * x == x for j in (1, 2, 3)):
            continue
        C = [(x.T * gram * g**j * x)[0] / denominator**2 for j in range(4)]
        faithful = C[0] + C[1] - C[2] - C[3]
        witnesses[(Fraction(faithful), Fraction(1, c))] += 1
        if (faithful > sp.Rational(1, c)
                or C[0] - C[1] - C[2] + C[3] > sp.Rational(1, b)
                or C[0] - 2 * C[1] + 2 * C[2] - C[3] > sp.Rational(1, a)):
            continue
        counts[2] += 1
        coefficients = (mult / denominator).charpoly().all_coeffs()
        if all((-1)**j * v > 0 for j, v in enumerate(coefficients)):
            counts[3] += 1
    assert vectors is not None
    counts[0] = vectors
    return triple, tuple(counts), witnesses


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("release", type=Path)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    if not __debug__ or args.workers < 1:
        parser.error("use Python without -O and specify a positive worker count")
    directory = classification_directory(args.release)
    fieldsolve = load_release(directory)
    lines = (directory / "fieldsolve_counts.txt").read_text().splitlines()[1:]
    records = {}
    for line in lines:
        row = tuple(map(int, line.split()))
        assert len(row) == 7 and row[:3] not in records
        records[row[:3]] = row[3:]
    triples = fieldsolve.candidates(10**8)
    assert len(triples) == len(records) == 131 and set(triples) == records.keys()
    with tempfile.TemporaryDirectory() as tmp:
        executable = str(Path(tmp) / "sextic_forward")
        source = Path(__file__).resolve().with_name("sextic_forward.cpp")
        subprocess.run([os.environ.get("CXX", "c++"), "-O2", "-std=c++17", "-fsanitize=undefined",
                        "-fno-sanitize-recover=undefined", str(source), "-o", executable], check=True)
        all_counts, all_witnesses = [], Counter()
        with ProcessPoolExecutor(args.workers, initializer=initialize_worker,
                                 initargs=(directory, executable)) as pool:
            for triple, counts, witnesses in pool.map(test_row, triples):
                assert counts == records[triple], (triple, counts, records[triple])
                print(*triple, *counts, flush=True)
                all_counts.append(counts)
                all_witnesses.update(witnesses)
    totals = tuple(map(sum, zip(*all_counts)))
    assert totals == (81451541, 12, 0, 0)
    assert all_witnesses == {(Fraction(7, 60), Fraction(1, 45)): 6,
                             (Fraction(19, 140), Fraction(1, 35)): 6}
    print("Verified all 131 rows. Totals for vectors, norm hits, Fourier survivors, positive survivors:", totals)
    for (cost, bound), n in sorted(all_witnesses.items()):
        print(f"{n} full-degree norm hits have faithful Fourier square {cost}, with bound {bound}.")


if __name__ == "__main__":
    main()
