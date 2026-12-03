"""Exact rank-12 split-object indicators in Q(zeta_48)."""
import json
from fractions import Fraction
from pathlib import Path

here = Path(__file__).resolve().parent
path = here / "klein_rank26_reconstruction.json"
if not path.is_file():
    path = here / "source" / "classification" / path.name
data = json.loads(path.read_text())
fusion = data["fusion_rules"]
s_matrix = data["normalized_S"]
twists = (12, 0, 0, 12, 21, 0, 12, 21, 4, 16, 8, 20, 5, 5, 13, 13,
          6, 6, 18, 18, 9, 9, 12, 0, 18, 0)


def restriction(target, label):
    return sum(fusion[a][target][label] for a in (1, 23, 25))


def zero_mod_phi48(values):
    # Phi_48(z) = z^16-z^8+1.
    for i in range(47, 15, -1):
        values[i-8] += values[i]
        values[i-16] -= values[i]
    return not any(values[:16])


for n in range(1, 49):
    trace = [Fraction(0)] * 48
    if n % 2 == 0:
        # C-factor semion normalization 1/sqrt(2). From the Ising
        # rows another 1/sqrt(2) per signed root. The split pair
        # contributes an additional factor 1/2.
        for row, forward_sign in ((1, 1), (0, -1)):
            for j in range(26):
                for k, coefficient in enumerate(reversed(s_matrix[row][j])):
                    for target, semion_shift in ((2, 0), (5, 12)):
                        amplitude = Fraction(coefficient) * restriction(target, j) / 4
                        exponent = 2*k + (2*twists[j] + semion_shift)*n
                        trace[(exponent + 3*n) % 48] += forward_sign * amplitude
                        trace[(exponent - 3*n) % 48] += amplitude
    if n % 8 == 4:
        sin_sign = 1 if n % 16 == 4 else -1
        trace[12] += sin_sign * (3 if n % 3 == 0 else 1)
    elif n % 8 == 0:
        sign = (-1)**(n//8)
        trace[0] -= sign * (3 if n % 3 == 0 else 1)
        trace[6] -= 2*sign
        trace[42] -= 2*sign
    assert zero_mod_phi48(trace), n
print("Verified all 48 indicators for Q modulo the 48th cyclotomic polynomial.")
