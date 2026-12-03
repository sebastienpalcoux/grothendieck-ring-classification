"""Exact augmented-rank obstructions for the unbalanced trivalent linear systems.

The derivation of the equations uses the same splitting bases as the near-group
root-balance verifier.  The rank proof itself has no coefficient-size hypothesis.
"""
from itertools import product
from pathlib import Path
from runpy import run_path
import numpy as np
from scipy.linalg import qr

# Reuse the certified complex intervals and coefficient matrices in the balance verifier.
path = Path(__file__).with_name("r10_verify_near_root_balance.py")
# Keep a reference to the live namespace used by the coefficient functions.
result = run_path(str(path), init_globals={"precision_bits": 2304})
ns = result["setup"].__globals__
S = ns["S"]
sqrt3_half = ns["c30"]
bases = ns["relations"]


def build_matrix(u, v):
    """Average in addition the interchanges of identical quaternionic lines."""
    def relations(key, eigenvalue):
        yield from bases(key, eigenvalue)
        if u != 2:
            yield tuple(i ^ 2 if i < 4 else i for i in key), 0, 0
        if v != 2:
            yield tuple(i ^ 2 if i >= 4 else i for i in key), 0, 0

    ns["relations"] = relations
    columns = []
    for exponent in (1, 3, 5):
        for odd in ((False,) if exponent == 3 else (False, True)):
            for orbit in ns["invariant_generators"](exponent):
                if not any(r == t or s == j or t == (j ^ 1) or (r == j and s == t)
                           for r, s, t, j in orbit):
                    continue
                f = ns["fdir"](exponent, odd)
                columns.append({k: [ns["rt"](5*phase)*w for w in f]
                                for k, phase in orbit.items()})
    ns["gencols"] = columns
    signs = [1]*u + [-1]*(4-u) + [1]*v + [-1]*(4-v)
    return ns["setup"](signs)


def proved_zero(col, other=None):
    # K=Q(zeta_60,u,v) has degree <=64. For each real/imag difference
    # Delta we have 300 Delta integral and every conjugate < 2^29 in
    # absolute value after this scaling. A nonzero norm consequently
    # forbids |Delta|<2^-2000. The two original arguments are complex,
    # so check both coordinates, using the certified binary intervals.
    cap = S >> 2000
    for i, entry in enumerate(col):
        diff = entry if other is None else entry + sqrt3_half*other[i]
        if max(abs(diff.r), abs(diff.i)) + diff.e >= cap:
            return False
    return True


def numerical_columns(cols):
    return np.array([[v.r/S for v in col] + [v.i/S for v in col] for col in cols]).T


def certify_rank(columns, independent, rows):
    # Certify nonsingularity through a rational approximate left inverse.
    z = numerical_columns(columns)[np.ix_(rows, independent)]
    denominator = 10**9
    approx = np.rint(denominator*np.linalg.inv(z)).astype(np.int64)
    error = 0
    for i, inv_row in enumerate(approx):
        row_sum = 0
        for j, index in enumerate(independent):
            col = columns[index]
            center, width = 0, 0
            for entry, r in zip(inv_row, rows):
                w = col[r % len(col)]
                val = w.r if r < len(col) else w.i
                center += int(entry)*val
                width += abs(int(entry))*w.e
            row_sum += abs(center - int(i == j)*S*denominator) + width
        error = max(error, row_sum)
    assert error < denominator*S


def verify(u, v):
    columns = build_matrix(u, v)
    # Check every proposed dependency on the actual coefficient field. Most
    # are zero columns or a -sqrt(3)/2 multiple of another column.
    active = [i for i, col in enumerate(columns[:-1]) if not proved_zero(col)]
    removable = {i for i in active if any(
        i != j and proved_zero(columns[i], columns[j]) for j in active
    )}
    kept = [i for i in active if i not in removable]
    assert all(any(proved_zero(columns[i], columns[j]) for j in kept) for i in removable)
    expected = 15 if u != 2 and v != 2 else 26
    assert len(kept) == expected, (u, v, len(kept), expected)
    kept.append(len(columns)-1)
    # Pivoting only proposes rows; the final inequality certifies them.
    d = numerical_columns(columns)[:, kept]
    _, _, indices = qr(d.T, pivoting=True, mode="economic")
    rows = [int(i) for i in indices[:len(kept)]]
    certify_rank(columns, kept, rows)
    print((u, v), "coefficient rank", expected, "augmented rank", expected+1, flush=True)


if __name__ == "__main__":
    for u, v in product((0, 2, 4), repeat=2):
        if (u, v) != (2, 2):
            verify(u, v)
