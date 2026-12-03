"""Closed all-power generalized rotations for the invertible inputs.

This checks identities with finite period, not an extrapolation from a
bounded list of tensor powers.  The manuscript derives from them that
every pointed near-group input has either an empty formal spectrum or
one eigenvalue of multiplicity one, at every power.  The rank18 unit
input has the same property.  Depends on the companion exact modular
data verifier, NumPy and SymPy.
"""
import numpy as np
from r11_near_generalized_rotations import (
    S, roots, generalized_near, generalized_modular,
)


def root(e):
    return roots[e % 30]


sqrt5 = root(6) + root(24) - root(12) - root(18)


def s_term(a, b, e=0):
    """90*S[a,b]*zeta30**e, as integral cyclotomic coefficients."""
    rational, radical = S[a, b]
    return rational * root(e) + radical * (
        root(e + 6) + root(e + 24) - root(e + 12) - root(e + 18)
    )


_, G, B, theta = generalized_near()
f = B[:18, :5]
assert set(int(x) for x in f.ravel()) == {0, 1}
for a in range(18):
    for r in range(5):
        lhs = s_term(a, 0) + s_term(a, 1)
        for q in range(1, 5):
            edge = 2 if q in (1, 4) else 3
            lhs = lhs + s_term(a, edge, 12 * r * q)
        assert np.array_equal(lhs, 90 * int(f[a, r]) * sqrt5)

for z in range(90):
    h, a = divmod(z, 18)
    for q in range(5):
        assert B[z, q] == f[a, (q - h) % 5]
        if B[z, q]:
            assert int(theta[z]) % 30 == (6 * (h*h - (q-h)**2)) % 30

# The ordinary x indicator formula used by the independent all-power proof.
from math import gcd
for m in range(1,31):
    u=(1+9*(-1)**m+8*int(m%3==0))//2
    if m%5:
        expected=(4+u*(0,1,-1,-1,1)[m%5])*root(0)
    else:
        expected=20*root(0)+u*sqrt5
    assert np.array_equal(G[m-1,5,0],expected)
    assert np.array_equal(G[m-1,:5,0].sum(axis=0),gcd(m,5)*root(0))

checked = 0
for m in range(1, 31):
    for p in range(5):
        for z in range(90):
            h = z // 18
            expected = int(B[z, (m*p) % 5]) * root(6 * (p*p*m - 2*p*h))
            assert np.array_equal(G[m - 1, p, z], expected)
            checked += 1

_, G_mod, _, theta_mod = generalized_modular()
for m in range(1, 31):
    for a in range(18):
        for b in range(18):
            z = 18*a + b
            assert np.array_equal(G_mod[m - 1, 0, z], int(a == b) * root(0))
            if a == b:
                assert int(theta_mod[z]) % 30 == 0

print('Verified the period30 ordinary indicator formula used in the all-power theorem.')
print('Verified the five-point Fourier kernel and every supported twist identity.')
print(f'Verified all {checked} periodic pointed generalized-indicator identities exactly.')
print('Verified all rank18 unit-input identities by exact cyclotomic arithmetic.')
print('Hence invertible inputs have nonnegative integral formal spectra at every power.')
print('No claim of all-power integrality for general noninvertible inputs is made.')
