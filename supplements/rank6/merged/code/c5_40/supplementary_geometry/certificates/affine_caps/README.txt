C5+40: exact affine mean and simultaneous cap saturation
======================================================

STATUS
This certificate verifies the affine-cap reduction in the balanced unitary
Izumi branch. The complete C5+40 construction is proved separately in
Chapter 13 of the merged book and checked by c5_40/run_all_checks.py.
The affine-cap certificate by itself checks only the reduction below.

RUN
    python verify_affine_caps.py

Dependencies: Python 3, SymPy, NumPy. The certificate was independently
verified in approximately 48 seconds on the working environment. Runtime
depends on the computer. No numerical optimizer or rank calculation is used.

CONTENTS
exact_affine_certificate.json contains only rational coefficient lists in
E=Q(zeta_60)[u]/(u^2-Xu+1). It records the 50 invariant-basis coefficients
of the affine mean and exact affine row witnesses. It is not a pickle.

exact_affine_common.py reconstructs the field, phase-orbit generators, and
all 233 complex affine cap equations. r10_verify_near_root_balance.py and
verify_near_izumi.py supply the inherited, explicit homogeneous index-phase
conventions; their use does not import a numerical tensor or rank result.

verify_affine_caps.py checks:
  * realness of all solution and witness coefficients under exact conjugation;
  * the selected-row weighted normality certificate;
  * all 128 partial traces, 100 vector-cap equations, and five vertex traces;
  * infinitesimal Sp(1)^4 invariance of the mean;
  * all five exact 4-by-4 cap Gram matrices;
  * the exact affine functional saturating all twenty cap vectors together;
  * all four exact crossed-trace radical formulas.

MATHEMATICAL CONTENT
For d=20+9sqrt(5), the cap matrices of the certified mean satisfy

    C_g^* C_g = I_4/5 - delta_(g,0) (2/d) 11^T.

The exact affine witness proves, for every homogeneous Izumi tensor
satisfying the original affine cap equations,

    sum_g Re Tr(C_g(mean)^* C_g(b)) = 4 - 8/d.

The actual unitary Gram equations give exactly the same total squared cap
norm. Subtracting yields a sum of twenty squared norms equal to zero.
Consequently every actual solution has exactly the certified cap columns.
Their invertible 4-by-4 compression blocks also fix the adjoint cap rows;
homogeneous rotations fix all pair caps. The separate exact harmonic-cap
certificate counts the remaining cap-free real tensor space as dimension1382.

See Chapter 12 of the merged rank-six book for the full proof, its
assumptions and exact field embedding. Chapter 13 solves the complete
reconstruction equations; the affine-cap reduction alone is not that
existence proof.
