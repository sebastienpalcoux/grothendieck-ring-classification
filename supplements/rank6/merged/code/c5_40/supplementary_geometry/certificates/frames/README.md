# Exact braid and frame certificates for C5+40

This folder is self-contained. It contains the exact scalar and finite-matrix
certificates used in the Round 12 braid/frame investigation, together with the
inherited rank-18 modular data and three-strand braid data. It needs no files
from the original archive, no network access, and no NumPy, SciPy, optimization
package, or numerical matrix tolerance.

The scripts verify necessary identities and explicit local frame models. They
do **not** provide a fusion-category associator, prove the full pentagon, or
establish nonexistence of C5+40.

## Requirements and one-command run

The complete suite was developed with Python 3.12 and SymPy 1.14.0. Install the
single dependency in your preferred Python environment, then run:

```sh
python -m pip install -r requirements.txt
python run_all.py
```

The runner stops on the first failed assertion and writes the complete output
to `verification_output.txt`. The charged-pencil and endpoint calculations
use exact quadratic extensions of a cyclotomic field and may take noticeably
longer than the elementary rational checks. There is no numerical stopping
criterion or random search.

## Individual commands and their scope

| Command | What it certifies |
| --- | --- |
| `python verify_near40.py` | The inherited rank-18 modular datum, Verlinde coefficients, forgetful map, and the finite checks already supplied with the manuscript. The accompanying Atlas JSON is only a data comparison. |
| `python verify_near_three_channels.py` | The inherited eighteen three-strand decompositions, exact positive forms, and adjacent spectral-projector traces. |
| `python forbidden_channel_frames.py` | Both individual cubic families: forbidden fusion channels, the rational compression polynomial, rank-four rational first-moment system, and exact isoclinic constants. This arithmetic applies to positive complex realizations as described in the proof. |
| `python exact_charged_pencil.py` | Both five-charge projector pencils, opposite root orientations, the exact latitude, and the two nonzero-charge scalar relations. |
| `python verify_shared_partition_scalar.py` | The exact scalar contradiction for the incompatible shared-partition sign branch. Its JSON report is generated locally. |
| `python exact_mixed_cap_system.py` | The exact rank-six mixed cap system, the coefficient `(1+sqrt(5))/6`, and the forced V values when the B/E overlaps are uniform. |
| `python exact_mixed_endpoint_coefficient.py` | Paired-charge pivotal reality and the nonzero squared coefficient of the complete partition-weighted mixed bridge sum. |
| `python exact_endpoint_interference.py` | Exact endpoint path magnitudes and interference reversal at all four nonzero charges. It imports and reruns the preceding coefficient certificate. |
| `python exact_qutrit_caps.py` | The exact real three-dimensional simplex forced in V by all fifteen cap channels, including the strict positivity gap. |
| `python exact_qutrit_caps.py Q` | The same calculation with the two cubic families interchanged. |
| `python exact_real_six_three_planes.py` | One explicit real rank-8/rank-10 Naimark pair over `Q(sqrt(5))` and its two distinct ordered five-projector traces. It is a local construction, not a proof that every frame is congruent to it. |
| `python exact_real_v_frame_classification.py` | The finite quaternionic normal forms in the elementary real and complex symmetric-bilinear six-plane classification: exactly two ordered classes, exchanged by odd relabelling, and one unordered class. |
| `python exact_cap_local_cubic.py` | The canonical frame's local four-dimensional cap space and its smooth determinant cubic; this rules out a proposed scalar-plus-skew identification, not the category. |

## Mathematical proofs in the merged book

The categorical-to-matrix implications are proved in Chapter 12, **Frames and
local near-group geometry**, of the single merged rank-six manuscript. That
chapter includes the individual-channel compression polynomial, common
partition and bad-branch exclusion, the quaternionic common-frame normal
forms, the fifteen-channel simplex, the real and complex symmetric-bilinear
six-plane classification, and the compatible local shared-frame model.

All six earlier TeX fragments have been incorporated into the main text.
They are not separate dependencies or companion papers. The certificates
here verify the finite arithmetic used by those proofs. Chapter 13 gives
the separate complete C5+40 associator construction and categorical
existence theorem.

## Arithmetic conventions

The inherited helper stores the modular S-matrix in `Q(sqrt(5))` and twist
exponents modulo 30. The braid scripts use exact algebraic-number arithmetic
in `Q(zeta_30)` and a specified quadratic extension containing the scalar
Weil packet. Root changes are performed as algebraic involutions. Ranks are
computed over the stated exact field or after exact rational expansion.

The only ordering choice in the V off-diagonal calculation selects the
positive real root of an explicitly split quadratic; it is checked using the
inherited rational interval for the real cyclotomic embedding. No decimal
approximation determines a certificate result.

The source JSON and two `verify_near*.py` helpers are inherited from the
attached Round 10 package. The remaining files contain the Round 12
certificates; their mathematical proofs are now in the merged book.
