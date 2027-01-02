# Rank-40 modular datum for R6_8_1660

With Python 3 and NumPy installed, run the following commands in the directory containing the certificate.

```sh
python verify_ising_rank37_exclusion.py
python verify_ising_rank40_twists.py
python verify_ising_modular_data.py
python verify_ising_relative_indicators.py
python verify_ising_modular_uniqueness.py
python verify_ising_boundary.py
```

The first command reconstructs all rank-37 branching candidates using the adjacent rank verifier, then excludes each with the spin determinant and the congruence commutator. The rank-40 twist checker then forces the relative duality (g,g) and determines all 40 twists up to reversal in the positive Galois normalization. The modular-data checker reads `ising_center_40.json` and verifies the full modular datum in characteristic zero. The relative-indicator checker reuses this verification, then tests the generalized rotation indicators of orders one, two and three for every simple insertion and every simple target object, both for the rank-six ring and for its rank-eighteen relative center.

The uniqueness checker identifies the eighteen low rows in characteristic zero and proves that modular identities determine the action on a 34-dimensional space. The six-dimensional spin calculation in the manuscript completes uniqueness in the positive Galois normalization, up to permutation and reversal.

## Encoding

All labels start at zero. Fix $z=\exp(2\pi i/48)$. Each row in `polynomials` is the coefficient vector in ascending powers of $z$, reduced modulo $z^{16}-z^8+1$. The array `S` gives a polynomial index for each entry of $48S$, and `T` gives the powers of $z$ on the diagonal. The rows of `restriction` give the restriction of each of the forty labels. Its first nine coordinates use lexicographic order on $(1,g,s)^2$, and its last nine give the coefficients in the same order times $t$.

## Audits

The generator convention is $S^2=C=(ST)^3$. The program checks $STS=T^{-1}ST^{-1}$ and $CT=TC$, so multiplying the first identity on the right by $TST$ proves the cube identity exactly. In this convention balancing takes the form
```math
S_{ij}=T_iT_j\sum_k N_{ij}^{k}S_{0k}T_k^{-1}.
```
The Gauss sum is $D$, the positive square root of the global dimension. The signed row permutations obey the twist-square law at all sixteen units modulo 48. Together with the checked commutation of $T^{16}$ and $ST^3S^{-1}$, these give the congruence criterion of Coste and Gannon, Theorem 2(b), with $N=48$. The orders 16 and 3 both occur in the twist spectrum, proving exact level. [Coste and Gannon](https://arxiv.org/abs/math/9909080)

The rank-40 fusion coefficients are first proposed by reduction at a split prime. The characteristic-zero identities $E_{ix}E_{jx}=E_{0x}\sum_kN_{ij}^kE_{kx}$, for $E=48S$, identify all 64,000 coefficients uniquely. The script checks all balancing and Vafa identities, the full based ring maps to ranks 18 and 6, all ordinary second indicators, and the vacuum vector $b$, for which $Sb=Tb=b$ and $\dim b=D$.

The centralizer has labels $0,1,\ldots,11,30,31,\ldots,39$. In this order, its label permutation into Anyon Atlas record F22-00431 is

```text
0 20 11 13 16 17 1 21 10 12 15 14 2 3 18 19 4 7 5 8 6 9
```

Reversing all twists gives the following permutation into F22-00432.

```text
0 20 11 13 15 14 1 21 10 12 16 17 3 2 19 18 9 6 7 4 8 5
```

These permutations match the rank-22 twists and all 10,648 fusion coefficients of the published full lifts. The certificate and its algebraic verification are independent of these catalogue comparisons. [F22-00431](https://anyonatlas.org/data/F22-00431) · [F22-00432](https://anyonatlas.org/data/F22-00432)

The six-label vacuum support is a candidate Lagrangian object. A categorical realization requires fusion and braiding isomorphisms and a connected étale algebra structure realizing this object. The determinant obstruction forces rank 40 for the center of any such categorification.

The boundary checker gives the only two positive based rings compatible with the Gram matrix of the six-label object. The second has an adjoint E6 subring and maximum multiplicity 16. It also compares the generalized indicators of that subring with the published Hong–Rowell–Wang data at every twist.
