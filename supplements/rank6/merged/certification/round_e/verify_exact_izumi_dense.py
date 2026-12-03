"""Independent, charge-free verification of Izumi (8.15)–(8.24) for C5 + 40.

Uses the released tensor by default. Pass a different file with --tensor.
Uses NumPy signed 64-bit integer contractions and SymPy modular square roots.
Each prime is independent. The final product certifies vanishing over Q.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from math import ceil, prod
from pathlib import Path

import numpy as np
from sympy import isprime, sqrt_mod


PRIMES = (1021, 4190161, 4192021, 4192561)
DENOMINATOR = 480
CLEARING_FACTOR = 57600 * DENOMINATOR**3
BAR = np.arange(8) ^ 1
SIGN = np.array([1, -1] * 4, dtype=np.int64)


def read_tensor(path):
    raw = path.read_bytes()
    data = json.loads(raw)
    values = [[Fraction(value) for value in row] for row in data["values"]]
    indices = np.array(data["indices"], dtype=np.int64)
    assert len(values) == 598 and all(len(row) == 64 for row in values)
    assert indices.shape == (5, 8, 8, 8, 8)
    assert 0 <= indices.min() and indices.max() < len(values)
    assert all(DENOMINATOR % value.denominator == 0 for row in values for value in row)
    numerators = np.array([[int(value * DENOMINATOR) for value in row] for row in values])
    assert np.max(np.abs(numerators)) <= 2700
    weights = [prod((3, 2, 1, 1, 4, 1)[j] for j in range(6) if n & (1 << j))
               for n in range(64)]
    tensor_norm = max(sum(abs(value) * weight for value, weight in zip(row, weights))
                      for row in values)
    assert tensor_norm == Fraction(303, 8)
    # Five group positions and eight choices for each of three internal
    # indices. On the right there are eight quadratic terms and one constant.
    dense_height = ceil(CLEARING_FACTOR * (
        5 * 8**3 * Fraction(3, 2)**2 * tensor_norm**3
        + 8 * 3 * tensor_norm**2 + Fraction(63, 10)))
    assert prod(PRIMES) > dense_height
    return numerators, indices, dense_height, sha256(raw).hexdigest()


def embeddings(prime):
    def roots(value):
        root = sqrt_mod(value % prime, prime)
        assert root is not None and root != 0
        root = int(root)
        return (root, prime - root)

    assert isprime(prime)
    result = []
    for r, s, imag in product(roots(5), roots(3), roots(-1)):
        for h, t in product(roots((r - 2) * pow(15, -1, prime)), roots(10 + 2*r)):
            for x in roots((-120 + 60*r + s*(3*r - 5)*t) * pow(480, -1, prime)):
                result.append((r, s, h, imag, t, x))
    assert len(result) == len(set(result)) == 64
    return result


def evaluate(numerators, indices, roots, prime):
    basis = np.array([prod(roots[j] for j in range(6) if n & (1 << j)) % prime
                      for n in range(64)], dtype=np.int64)
    values = (numerators @ basis) % prime * pow(DENOMINATOR, -1, prime) % prime
    return values[indices]


def require_equal(lhs, rhs, prime, equation):
    nonzero = (lhs - rhs) % prime != 0
    if nonzero.any():
        index = tuple(np.unravel_index(nonzero.argmax(), nonzero.shape))
        raise ArithmeticError(f"Equation {equation} failed at {index} modulo {prime}")


def check_evaluation(prime, roots, numerators, indices):
    r, s, h, imag, t, x = roots
    b = evaluate(numerators, indices, roots, prime)
    conjugate = evaluate(numerators, indices, (r, s, h, -imag, t, x), prime)
    q = (r - 1 + imag*t) * pow(4, -1, prime) % prime
    xi = (1 + imag*s) * pow(2, -1, prime) % prime
    c = np.array([xi]*4 + [pow(xi, -1, prime)]*4, dtype=np.int64)
    cbar = np.array([pow(int(value), -1, prime) for value in c], dtype=np.int64)
    inverse_d = pow(20 + 9*r, -1, prime)
    inverse_root = pow(r, -1, prime)
    eye = np.eye(8, dtype=np.int64)
    identity_tensor = np.outer(eye.ravel(), eye.ravel())
    eye64 = np.eye(64, dtype=np.int64)
    rn, sn, tn, un = np.ix_(*(np.arange(8) for _ in range(4)))
    require_equal(np.einsum("rsru->su", b[0]), -inverse_d * eye, prime, "8.16")
    require_equal(np.einsum("rsts->rt", b[0]), -inverse_d * eye, prime, "8.17")
    for g in range(5):
        phase = pow(q, 2*g*g, prime)
        fourier = sum(pow(q, g*j, prime) * b[j] for j in range(5)) % prime
        factor = -SIGN[rn] * SIGN[tn] * c[un] * phase % prime
        require_equal(inverse_root * fourier, factor*b[g, sn, BAR[tn], BAR[rn], un],
                      prime, "8.15")
        matrix = b[g].transpose(0, 2, 1, 3).reshape(64, 64)
        adjoint = conjugate[g].transpose(0, 2, 1, 3).reshape(64, 64).T
        target = pow(5, -1, prime)*eye64 - int(g == 0)*inverse_d*identity_tensor
        require_equal(adjoint @ matrix, target, prime, "8.18")
        require_equal(matrix @ adjoint, target, prime, "8.19")
        factor = SIGN[sn] * SIGN[un] * phase % prime
        require_equal(conjugate[g], factor*b[-g, tn, BAR[sn], rn, BAR[un]], prime, "8.21")
        factor = SIGN[tn] * SIGN[rn] * ((c[rn]*cbar[tn]) % prime) * phase % prime
        require_equal(conjugate[g], factor*b[-g, BAR[rn], un, BAR[tn], sn], prime, "8.22")
        factor = SIGN[rn] * SIGN[sn] * SIGN[tn] * SIGN[un] * c[tn] * cbar[rn] % prime
        require_equal(b[g], factor*b[g, BAR[tn], BAR[un], BAR[rn], BAR[sn]], prime, "8.23")
    # (8.20) imposes equality of multiplicity characters, all of which are trivial.

    # Output axes below are v,w,r,u,p,z in that order. The integer matrices
    # multiply nonnegative residues and have inner dimension at most 64.
    # Products with scalar phases are reduced separately.
    assert 64*(prime - 1)**2 < np.iinfo(np.int64).max
    first = conjugate.reshape(5, 512, 8)                # (v,w,a), s
    second = b[:, BAR, :, :, :][:, :, :, BAR, :].reshape(5, 512, 8)  # (r,u,t), s
    third = ((b * ((SIGN*cbar) % prime)) % prime).reshape(5, 64, 64)  # (p,z), (a,t)
    constant = np.zeros((8,)*6, dtype=np.int64)
    inverse_d_root = pow((20 + 9*r)*r, -1, prime)
    for u, v, z in product(range(8), repeat=3):
        constant[v, BAR[v], u, u, BAR[z], z] = c[u]*SIGN[z]*SIGN[v]*inverse_d_root % prime

    for shift_h in range(5):
        contracted_s = []
        for g in range(5):
            inner = (first[g] @ second[(g + shift_h) % 5].T) % prime
            contracted_s.append(inner.reshape(64, 8, 64, 8).transpose(0, 2, 1, 3).reshape(4096, 64))
        rhs_second = b[shift_h][:, BAR, :, :][:, :, :, BAR].transpose(1, 3, 0, 2).reshape(512, 8)
        for shift_k in range(5):
            lhs = np.zeros((4096, 64), dtype=np.int64)
            for g in range(5):
                lhs += (contracted_s[g] @ third[(g + shift_k) % 5].T) % prime
            lhs = lhs.reshape((8,)*6) * (SIGN*c)[None, None, :, None, None, None]
            rhs_first = b[shift_k].transpose(0, 2, 3, 1).reshape(512, 8)
            rhs = ((rhs_first @ rhs_second.T) % prime).reshape((8,)*6).transpose(1, 3, 2, 4, 0, 5)
            rhs = rhs * pow(q, -shift_h * shift_k, prime) % prime
            rhs *= SIGN[None, :, None, None, None, None] * SIGN[None, None, None, :, None, None]
            require_equal(lhs + constant, rhs, prime, f"8.24 at h={shift_h}, k={shift_k}")


def check_prime(args):
    prime, numerators, indices = args
    for roots in embeddings(prime):
        check_evaluation(prime, roots, numerators, indices)
    return {"prime": prime, "evaluations": 64, "cubic_entries_per_evaluation": 25*8**6}


def main():
    if not __debug__:
        raise RuntimeError("Assertions must be enabled for the structural and height checks.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tensor", type=Path, default=Path(__file__).resolve().parents[2] / "code/c5_40/exact_construction/exact_izumi_tensor.json")
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    if not 1 <= args.workers <= len(PRIMES):
        parser.error("choose 1 to 4 workers")
    numerators, indices, height, digest = read_tensor(args.tensor)
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        results = list(pool.map(check_prime, [(p, numerators, indices) for p in PRIMES]))
    print(json.dumps({"passed": True, "tensor_sha256": digest, "primes": results,
                      "cubic_entries_checked": len(PRIMES)*64*25*8**6,
                      "dense_coefficient_height": height, "prime_product": prod(PRIMES)},
                     indent=2))


if __name__ == "__main__":
    main()
