"""Exact fusion coefficients and cyclic invariant dimensions for the half-E6 bridge."""
from verify_ising_boundary import Q, branch, order, Falt, ids, xi, exps, roots, one, np
half = (Q @ branch // 2)[order]
T = np.array([0, 0, 0, 1, 0, 1], dtype=int)
T2 = np.einsum("i,j,ijk->k", T, T, Falt)
assert T2.tolist() == [2, 1, 4, 11, 11, 30]
indicator = lambda n: half @ xi[(n * exps) % 48, ids[0]]
assert (indicator(2) == 48 * one).all()
assert np.array_equal(indicator(3)[3], 48 * one)
assert np.array_equal(indicator(3)[5], 48 * (2 * one + roots[8]))
assert T2 @ T == 41
assert np.array_equal(48 * 41 * one + T @ (indicator(3) + indicator(-3)), 48 * 3 * 16 * one)
print("The half-E6 Morita bridge requires 16 cyclic cubic coordinates.")
