# Rank-29 tube data of Qiyue Tang

These numerical extracts accompany §9.1 of the rank-seven manuscript. They preserve Tang’s zero-based tube labels. The source is Qiyue Tang, *Lusztig’s Fourier matrix conjecture for finite noncrystallographic Coxeter groups*, Appendix B.3. [Paper](https://hexagonmath.org/2611.00362v1) · [Original GitHub archive](https://github.com/tqyqiqi1509/lusztig-fourier-conjecture/blob/502c80a29f1e227e5a0658cbeea8f6d1a2f5e70a/Lusztig_Fourier_Conjecture_Complete_Package.zip)

| Extract | Original JSON file under `source_package/fourier_s/computations` | SHA-256 of the original file |
| --- | --- | --- |
| [Dimensions and twists](a3_dimensions_and_twists.json) | `a3_exact_primitives_29.json` | `7493c678435cad5d9767016914076956dcf48a0549cdcf544f45c3a4280e4512` |
| [Modular matrices and duality](a3_modular_matrices.json) | `a3_modular_exact_reconstruction.json` | `5a5311e8f182454183e7fd200642f05be24086f0a2dd17a86eed8d6daabd3fbe` |

For the dimension file, each coefficient vector is in the power basis of `Q(zeta_60)`, in ascending order. In the original file the other three components over this field vanish for every dimension. Both twist arrays give exponents of `zeta_60`. The matrix file retains the cyclotomic numerators of `60S` and the duality permutation. Its polynomial fixes the same power basis.

Tang’s original ZIP contains the tube calculations and the certified comparison to these modular matrices. The [verification record](../MODULAR_DATA.md) gives the command for replaying the comparison with the original ZIP.
