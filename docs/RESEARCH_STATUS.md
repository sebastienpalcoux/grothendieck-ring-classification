# Current research frontier

**Rank-eight revision · 19 December 2026.** The [rank-eight paper](../manuscripts/revised/rank8.pdf) realizes R8_3_1154 as H₄, row 95. **R8_3_928 and R9_2_137 remain open in the census.** The unrestricted rank-eight classification is partial. The paper lists 127 models and four explicit candidates, three of them above the census cutoff. [Open census tensors](../site/dist/downloads/census-open-cases.py)

> **Primarily AI-generated research. Complete human verification is pending.** Exact checks establish only their stated computational scope.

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
61. Rank eight through multiplicity three has 4,404 exclusions, 95 unitary
models and one unresolved case.

### R8_3_1154 is realized

[Theorem 26.1](../manuscripts/revised/rank8.pdf#page=193) identifies H₄, a Morita dual of the positive Fibonacci Hecke category of type A₃ on a module with four simples. The [unitary source](../manuscripts/revised/rank7.tex#L15575-L15586) and [Chen, Ferrer, Hungar, Penneys and Sanford, Corollary 5.13](https://doi.org/10.1112/jlms.70532) give a unitary realization. Noncommutativity excludes a braiding.

The [profile-to-paper map](../manuscripts/revised/catalogues/rank8-atlas.json) takes the Atlas indices to `[0,4,7,1,2,3,6,5]` in row 95. It preserves the unit and all 512 structure constants. The [earlier conditional calculation](../evidence/frontier/replay/current/r1154/CONDITIONAL_RANK7_ROUTE.md) is retained for the history of the problem.

## General exclusion of R8_3_1768

Conjugation X tensor V tensor X* preserves the symmetry sign of a nondegenerate pivotal self-duality on V. Opposite-sign self-dual constituents must occur evenly. The exact R1768 product violates this condition. The general-complex conclusion retains the earlier sphericalization/Galois existence gate and complete center-domain theorem as explicit premises. All six required rational separation certificates replay over the complete allowed columns.

[Full proof](../evidence/frontier/replay/new/r1768/PALINDROMIC_EXCLUSION.md)

## Two open census cases

### R8_3_928 remains open as A1

The [basis map](../manuscripts/revised/catalogues/rank8-atlas.json) is `[0,3,7,2,6,5,1,4]`. The rank-eight paper [determines the rank-20 modular data](../manuscripts/revised/rank8.tex#L82033-L82040) up to simultaneous permutation. They [agree](../manuscripts/revised/rank8.tex#L110952-L110958) with [Anyon Atlas B20-02148](https://anyonatlas.org/data/B20-02148). Its candidate algebra has support {0, 7, 11, 18}. The required modular category with a nontrivial connected étale algebra remains to be constructed or ruled out.

[Earlier center restrictions](../evidence/frontier/replay/current/r928/REPORT.md) · [Exact rank-20 data](../manuscripts/revised/verification/rank8/A1-centralizer.json)

### R9_2_137

Full-column Galois symmetry and nine exact integral Verlinde bounds exclude the positive Tambara–Yamagami sign in a positive spherical representative. The negative sign retains a checked rational necessary-condition witness, not a categorification. The ring remains unresolved.

[Proof and precise gap](../evidence/frontier/replay/current/r137/NEW_RESULTS.md)

Necessary-condition witnesses and candidate algebras are not counted as categorical models. [Open census tensors](../site/dist/downloads/census-open-cases.py) · [Atlas](https://sebastienpalcoux.github.io/grothendieck-ring-classification/unresolved.html)

## Beyond the rank-eight census

In [Table 2](../manuscripts/revised/rank8.tex#L573-L589), A2, A3 and A4 have multiplicities 15, 21 and 42. The four candidates A1–A4 exhaust the remaining possibilities with a proper nontrivial fusion subcategory. The simple commutative case also remains incomplete. [All 127 models and four candidates](../manuscripts/revised/catalogues/rank8.json).
