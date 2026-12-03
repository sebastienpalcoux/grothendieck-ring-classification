"""Enumerate possible half-E6 to rank-eight Morita bimodule actions."""
from collections import defaultdict
from itertools import permutations, product
import numpy as np

eye = np.eye(3, dtype=int)
swap = np.array([[0, 1, 0], [1, 0, 0], [0, 0, 1]])
rho = (np.array([[0, 0, 1], [0, 0, 1], [1, 1, 2]]),
       np.array([[1, 1, 1], [1, 1, 1], [1, 1, 0]]))
coeff = [eye + swap + 2 * h for h in rho]
identity = np.eye(6, dtype=int)
group = np.kron(np.eye(2, dtype=int), swap)
differences = np.kron(np.eye(2, dtype=int), np.array([[1], [-1], [0]]))
diagonal = np.diag([1, -1])
exchange = np.array([[0, 1], [1, 0]])

def blocks(i, j):
    for b, d, e in product(range(8), repeat=3):
        if i == j:
            a, c = e - b + (4*i - 2)*d, d
        else:
            a, c = e - b, d + (2*i - 1)*e
        if 0 <= a <= 7 and 0 <= c <= 7:
            yield np.array([[a,b,c], [b,a,c], [d,d,e]])

def diagonal_blocks(i):
    result = defaultdict(list)
    for mat in blocks(i, i):
        key = (eye + coeff[i] @ mat - mat @ mat).tobytes()
        result[key].append(mat)
    return result

def right_compatible(y, h):
    sums = [h @ (identity + y), h @ (y - identity), (identity + group) @ y]
    for a, c in permutations((diagonal, exchange)):
        for sign_a, sign_b, sign_c in product((1, -1), repeat=3):
            signed = [sign_a * a, sign_b * a @ c, sign_c * c]
            twice = [v + differences @ s @ differences.T for v,s in zip(sums, signed)]
            if all(not (v % 2).any() and v.min() >= 0 and (group @ v).min() >= 0
                   for v in twice):
                return True
    return False

def canonical(a, b, c, same):
    values = [(a.tobytes(), u.tobytes(), c.tobytes()) for u in (b, swap @ b)]
    if same:
        values += [(c.tobytes(), u.T.copy().tobytes(), a.tobytes())
                   for u in (b, swap @ b)]
    return min(values)

for i, j in [(0, 0), (0, 1), (1, 1)]:
    h = np.block([[rho[i], 0*eye], [0*eye, rho[j]]])
    candidates = set()
    first, last = diagonal_blocks(i), diagonal_blocks(j)
    for b in blocks(i, j):
        if not b.any():
            continue
        for a, c in product(first[(b @ b.T).tobytes()], last[(b.T @ b).tobytes()]):
            if not np.array_equal(a @ b + b @ c, coeff[i] @ b):
                continue
            y = np.block([[a,b], [b.T,c]])
            if not np.array_equal(y @ differences, differences):
                continue
            if right_compatible(y, h):
                candidates.add(canonical(a, b, c, i == j))
    expected = {canonical(eye, rho[i], eye + 2*rho[i], True)} if i == j else set()
    assert candidates == expected, (i, j, len(candidates))
    print('Component types', i, j, 'surviving actions', len(candidates))

# In certificate numbering both restrictions have the same pair differences.
from verify_ising_boundary import Q, branch, exps, ids, one, roots, xi
half_branch = (Q @ branch // 2)[[0, 1, 4, 2, 5, 3]]
delta = np.array([0, 0, 0, 2, -2, 0])
for mat, third in ((branch, one + roots[8]), (half_branch, one)):
    assert np.array_equal(mat[:,16] - mat[:,17], delta)
    for v in (3, 4):
        for power, expected in ((2, one), (3, third)):
            value = mat[v] @ xi[(power * exps) % 48, ids[0]]
            assert np.array_equal(value, 48 * expected)
print('Second and third indicators verified in the exact cyclotomic field.')
