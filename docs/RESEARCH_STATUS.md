# Current research frontier

**Current classification · 3 December 2026, revision 20261203e.** Rank six has an unrestricted classification of **61 realized based rings**. The repository's remaining general categorification questions are exactly **R8_3_928, R8_3_1154 and R9_2_137**.

> **AI-generated research; independent human verification pending.** Exact checks establish only their stated computational scope.

[Merged rank-six manuscript](../manuscripts/rank6.pdf) · [Single source](../manuscripts/rank6.tex) · [Rank-six exact checks](../supplements/rank6/merged/README.md) · [Earlier frontier proofs](../evidence/frontier/README.md)

## Completed constructions

The merged book supplies unitary realizations for the former open rings
R6_4_155 and R6_8_1660 and for the rank-eight Morita partner R8_3_941.
The exact construction statements are identified by stable labels in the
[canonical source](../manuscripts/rank6.tex):

| Ring | Construction statement |
|---|---|
| R6_4_155 | `thm:r9-klein-realized` |
| R6_8_1660 | `thm:r9-ising-bridge` |
| R8_3_941 | `thm:r9-rank-eight-realization` |
| Half-E6 extension, multiplicity 16 | `thm:r9-half-realized` |
| C5+40, multiplicity 40 | `thm:r12-near40-realized` |

The rank-six census through multiplicity nine now contains 25,362 exclusions,
59 models and zero unresolved cases among the same 25,421 inputs. Its two
additional models, at multiplicities 16 and 40, give the unrestricted total of
61. Rank eight through multiplicity three has 4,404 exclusions, 94 unitary
models and two unresolved cases. The earlier necessary-condition searches
retain their historical scope; they do not supply the new existence proofs.

## General exclusion of R8_3_1768

Conjugation X tensor V tensor X* preserves the symmetry sign of a nondegenerate pivotal self-duality on V. Opposite-sign self-dual constituents must occur evenly. The exact R1768 product violates this condition. The general-complex conclusion retains the earlier sphericalization/Galois existence gate and complete center-domain theorem as explicit premises. All six required rational separation certificates replay over the complete allowed columns.

[Full proof](../evidence/frontier/replay/new/r1768/PALINDROMIC_EXCLUSION.md)

## Three unresolved cases

### R8_3_928

Three of four necessary center patterns are excluded. For the positive spherical representative in the existence reduction, the surviving Drinfeld center must have rank 40 and split as Z(C) = Sem⁻ ⊠ B, with B of rank 20 (or the conjugate orientation). Sem⁻ is the rank-two opposite semion category. Anyon Atlas B20-02148, Galois orbit 20.167, supplies exact candidate modular data for B; uniqueness of the full data is unproved. Neither a category realizing B nor the required separable algebra is constructed. R928 remains unresolved.

[Proof and precise gap](../evidence/frontier/replay/current/r928/REPORT.md)

### R8_3_1154

One branch of a hypothetical smallest algebra 1+X4 forces an explicit simple rank-seven Morita-dual fusion ring. The algebra and module associators are unconstructed, and the other based-module branch also survives. General categorification remains unresolved.

[Proof and precise gap](../evidence/frontier/replay/current/r1154/CONDITIONAL_RANK7_ROUTE.md)

### R9_2_137

Full-column Galois symmetry and nine exact integral Verlinde bounds exclude the positive Tambara–Yamagami sign in a positive spherical representative. The negative sign retains a checked rational necessary-condition witness, not a categorification. The ring remains unresolved.

[Proof and precise gap](../evidence/frontier/replay/current/r137/NEW_RESULTS.md)

Necessary-condition witnesses and candidate algebras are not counted as categorical models. [Current tensors](../data/current_remaining_cases.py) · [Atlas](https://sebastienpalcoux.github.io/grothendieck-ring-classification/unresolved.html)
