# Historical 38-case study and current proof references

<!-- current-frontier -->
**Rank eight · 28 December 2026.** The [Fibonacci and semion model](https://sebastienpalcoux.github.io/grothendieck-ring-classification/constructions.html#Rank8-H40) is No. 103. See the [correction and proof](RANK8_CHANGES.md). The [joint manuscript](../manuscripts/revised/rank8.pdf) by Sébastien Palcoux and Kai Wang classifies all 134 rings. [Table 1](../manuscripts/revised/verification/rank8/models.tex) gives a model for each ring. [Section 748](../manuscripts/revised/rank8.pdf#page=2155) concludes the proof of completeness. **R9_2_137 is the only open case in the released census ranges.** [Current status and proofs](RESEARCH_STATUS.md) · [Open census tensor](../site/dist/downloads/census-open-cases.py)
<!-- /current-frontier -->

Of the 3,527 rank-eight rings of exact multiplicity three, 3,508 have general exclusions and 19 have unitary models. The [rank-six paper](../manuscripts/revised/rank6.pdf) supplies the Morita partner R8_3_941. The [rank-eight paper](../manuscripts/revised/rank8.pdf) supplies the quaternion ring for R8_3_928 (No. 94, formerly A1) and the Hecke dual H₄ for R8_3_1154 (No. 96, formerly No. 95). R8_3_436 retains its independent general exclusion. The [96 basis maps](../manuscripts/revised/catalogues/rank8-atlas.json) compare the constructions with the earlier Atlas profiles. The underlying census is unchanged.

**Rank-seven correction · 13 December 2026.** Section 13.5 withdraws the two proposed inversion constructions. The [twist-order obstruction](../manuscripts/rank7/papers/inversion_orbifold_model.tex) excludes `R7_4_35` and `R7_4_2665` over ℂ. The full rank-seven census through multiplicity five now has 9,978 general exclusions and 28 unitary models.

> **AI-generated research · independent verification pending.** Treat these
> results, proofs, code and data with caution. They have not yet been
> independently verified by human experts or formalized in Lean. Automated
> checks establish only their stated computational scope.

**All 38 cases in this sample are decided, with 31 general exclusions
and seven unitary constructions.** The two rank-six constructions
settled the previously open cases. All ten rank-seven cases in this
sample have general exclusions after the December correction.

A general exclusion concerns arbitrary complex fusion categories, without an
initial pivotality, sphericality or unitarity assumption. A unitary construction
establishes at least one realization, not uniqueness or unitarity of every
realization. Necessary-condition witnesses do not settle a general question.
All accepted arguments remain subject to independent mathematical verification.

Read the [merged rank-six manuscript](../manuscripts/rank6.pdf),
[rank-seven manuscript](../manuscripts/rank7/papers/manuscript.pdf) and
[earlier bounded rank-eight manuscript](../manuscripts/rank8/paper/rank8.pdf).
The source links below identify the current integrated proof or open-case
section; the stable LaTeX label locates the exact statement in that source.

## The two formerly open rank-six cases

| Case | Current status | Current proof and manuscript |
|---|---|---|
| `R6_4_155` | **Unitarily realized.** The Klein extension construction supplies the model. | [Canonical source](../manuscripts/rank6.tex), `thm:r9-klein-realized` · [Earlier necessary-condition investigation](../evidence/frontier/replay/current/r155/CONTINUATION.md) |
| `R6_8_1660` | **Unitarily realized.** The separable-algebra bridge gives a realization Morita equivalent to the quartic half-E6 extension. The same Morita class contains the constructed rank-eight model R8_3_941. | [Canonical source](../manuscripts/rank6.tex), `thm:r9-ising-bridge` and `thm:r9-rank-eight-realization` · [Earlier conditional investigation](../evidence/frontier/replay/current/pair/REPORT.md) |

## Rank 7: accepted decisions

| Case | Scope of decision | Argument or construction | Current proof |
|---|---|---|---|
| `R7_3_146` | General exclusion | Galois symmetry and two center moments | [Source](../manuscripts/rank7/papers/quadratic_center_trace.tex) (`thm:quadratic-center-trace`) |
| `R7_3_601` | General exclusion | Simple-center induction lattice | [Source](../manuscripts/rank7/papers/r601_center_lattice.tex) (`thm:r601-center-lattice`) |
| `R7_3_1022` | General exclusion | Inverse V4 Morita reduction to a near-group obstruction | [Source](../manuscripts/rank7/papers/inverse_v4_morita.tex) (`thm:r1022-general`) |
| `R7_4_35` | General exclusion | Twist orders in the Drinfeld center, Klein four group | [Source](../manuscripts/rank7/papers/inversion_orbifold_model.tex) (`thm:twist-order`) |
| `R7_4_106` | General exclusion | Galois symmetry and two center moments | [Source](../manuscripts/rank7/papers/quadratic_center_trace.tex) (`thm:quadratic-center-trace`) |
| `R7_4_2053` | General exclusion | Dihedral Morita reduction to the R8_1_18 obstruction | [Source](../manuscripts/rank7/papers/r2053_r18_reduction.tex) (`thm:r2053-final`) |
| `R7_4_2155` | General exclusion | Galois symmetry and two center moments | [Source](../manuscripts/rank7/papers/quadratic_center_trace.tex) (`thm:quadratic-center-trace`) |
| `R7_4_2591` | General exclusion | Twisted V4 Morita obstruction | [Source](../manuscripts/rank7/papers/r2591_staged_morita.tex) (`thm:r2591-staged-morita`) |
| `R7_4_2603` | General exclusion | Reciprocity and two center moments | [Source](../manuscripts/rank7/papers/r2603_center_moments.tex) (`thm:r2603-center-moments`) |
| `R7_4_2665` | General exclusion | Twist orders in the Drinfeld center, cyclic group | [Source](../manuscripts/rank7/papers/inversion_orbifold_model.tex) (`thm:twist-order`) |

## Rank 8: accepted decisions

| Case | Scope of decision | Argument or construction | Current proof |
|---|---|---|---|
| `R8_1_9` | General exclusion | Cyclic induction phase multiplicities | [Source](../manuscripts/rank8/paper/r9_pointed_class2.tex) (`thm:r9-center-trace`) |
| `R8_1_18` | General exclusion | Modular STS identity and a fourth-moment projection | [Source](../manuscripts/rank8/paper/r18_center_trace.tex) (`thm:r18-sts-moments`) |
| `R8_1_49` | General exclusion | Frobenius–Schur parity and inverse Morita reduction | [Source](../manuscripts/rank8/paper/unified_20261016.tex) (`prop:r49-fs-morita`) |
| `R8_2_24` | General exclusion | Inner-square obstruction from short gauge weights and tensor-functor rigidity | [Source](../manuscripts/rank8/paper/r24_inner_square.tex) (`thm:r24-general-exclusion`) |
| `R8_2_33` | General exclusion | Conductor-seventeen indicator balance | [Source](../manuscripts/rank8/paper/q17_indicator_balance.tex) (`thm:q17-five-exclusions`) |
| `R8_2_36` | General exclusion | Conductor-seventeen indicator balance | [Source](../manuscripts/rank8/paper/q17_indicator_balance.tex) (`thm:q17-five-exclusions`) |
| `R8_2_37` | Unitary construction | Nonsplit C2 extension of the unitary 2D2 category | [Source](../manuscripts/rank8/paper/unified_20261016.tex) (`prop:r37-model`) |
| `R8_2_76` | General exclusion | Conductor-seventeen indicator balance | [Source](../manuscripts/rank8/paper/q17_indicator_balance.tex) (`thm:q17-five-exclusions`) |
| `R8_2_152` | General exclusion | Algebraic rigidity of the 2D2 module graph | [Source](../manuscripts/rank8/paper/unified_20261016.tex) (`prop:2d2-four-general`) |
| `R8_2_153` | General exclusion | Algebraic rigidity of the 2D2 module graph | [Source](../manuscripts/rank8/paper/unified_20261016.tex) (`prop:2d2-four-general`) |
| `R8_2_166` | General exclusion | Algebraic rigidity of the 2D2 module graph | [Source](../manuscripts/rank8/paper/unified_20261016.tex) (`prop:2d2-four-general`) |
| `R8_2_170` | General exclusion | Odd-involution Morita reduction to a near-group obstruction | [Source](../manuscripts/rank8/paper/unified_20261016.tex) (`prop:r170-morita`) |
| `R8_2_190` | General exclusion | Fibonacci character parity | [Source](../manuscripts/rank8/paper/unified_20261016.tex) (`thm:fib-character-parity`) |
| `R8_2_314` | General exclusion | Pointed support of a twisted half-braiding | [Source](../manuscripts/rank8/paper/unified_20261016.tex) (`prop:twisted-two`) |
| `R8_2_342` | General exclusion | Quantum-group inverse-Morita rigidity | [Source](../manuscripts/rank8/paper/unified_20261016.tex) (`prop:r342-morita`) |
| `R8_2_412` | General exclusion | Conductor-seventeen indicator balance | [Source](../manuscripts/rank8/paper/q17_indicator_balance.tex) (`thm:q17-five-exclusions`) |
| `R8_2_432` | General exclusion | Pointed support of a twisted half-braiding | [Source](../manuscripts/rank8/paper/unified_20261016.tex) (`prop:twisted-two`) |
| `R8_2_446` | General exclusion | Conductor-seventeen indicator balance | [Source](../manuscripts/rank8/paper/q17_indicator_balance.tex) (`thm:q17-five-exclusions`) |
| `R8_2_489` | General exclusion | Fibonacci character parity | [Source](../manuscripts/rank8/paper/unified_20261016.tex) (`thm:fib-character-parity`) |
| `R8_2_495` | General exclusion | Algebraic rigidity of the 2D2 module graph | [Source](../manuscripts/rank8/paper/unified_20261016.tex) (`prop:2d2-four-general`) |
| `R8_2_535` | Unitary construction | Dual of the Q-system 1+rho in a unitary HI(C6) category | [Source](../manuscripts/rank8/paper/unified_20261016.tex) (`prop:r535-model`) |
| `R8_2_630` | General exclusion | Third-indicator triangle obstruction at conductor forty | [Source](../manuscripts/rank8/paper/q630_weighted_indicator.tex) (`thm:q630-exclusion`) |
| `R8_2_666` | Unitary construction | Pointed centralizer in the center of NG(C4,4) | [Source](../manuscripts/rank8/paper/unified_20261016.tex) (`prop:c4-centralizer`) |
| `R8_2_671` | General exclusion | Conductor-forty center trace obstruction | [Source](../manuscripts/rank8/paper/r671_center_trace.tex) (`thm:r671-center-trace`) |
| `R8_2_820` | Unitary construction | Nonpointed center factor of NG(C5,5); auxiliary group C3 × C3 | [Source](../manuscripts/rank8/paper/unified_20261016.tex) (`prop:near-group-centralizers`) |
| `R8_2_869` | Unitary construction | Nonpointed center factor of NG(C5,5); auxiliary group C9 | [Source](../manuscripts/rank8/paper/unified_20261016.tex) (`prop:near-group-centralizers`) |

## Classification boundary of the historical study

The 17 October study covered rank six through multiplicity nine,
rank seven through four and rank eight through two. It left two
rank-six cases open and counted the two withdrawn rank-seven models.
Its archived receipts reproduce that snapshot. The corrected rank-seven
classification through four has 4,174 exclusions and 27 models. The
rank-eight result through two remains 896 exclusions and 77 models.

To validate the current publication and request the preserved historical
certificate chain, run from the repository root:

```bash
python3 tools/restore_data.py
python3 tools/verify_current_publication.py --historical
python3 -O tools/verify_current_publication.py --historical
```

These checks validate the accepted inventory and its source-bound computational
dependencies. They do not replace the full base-certificate replays or prove
categorical coherence. See [verification scope](PREPUBLICATION_REVIEW.md),
[complete replay instructions](VERIFY.md) and [source provenance](PROVENANCE.md).
