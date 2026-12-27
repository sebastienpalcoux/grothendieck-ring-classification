# Current research frontier

**Rank eight · 28 December 2026.** See the [correction to v3](RANK8_CHANGES.md). The [joint manuscript](../manuscripts/revised/rank8.pdf) by Sébastien Palcoux and Kai Wang classifies all 134 rings. [Table 1](../manuscripts/revised/verification/rank8/models.tex) gives a model for each ring. [Section 748](../manuscripts/revised/rank8.pdf#page=2155) concludes the proof of completeness. **R9_2_137 is the only open case in the released census ranges.** [Open census tensor](../site/dist/downloads/census-open-cases.py)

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
61.

## Rank eight through multiplicity three

The 4,500 census inputs now have 4,404 general exclusions and 96 unitary models. The [basis maps](../manuscripts/revised/catalogues/rank8-atlas.json) identify the 96 Atlas profiles with the first 96 rings in [Table 1](../manuscripts/revised/verification/rank8/models.tex). The [comparison](../manuscripts/revised/catalogues/compare_rank8.py) preserves the unit and all 512 structure constants of each profile.

### R8_3_928 is the quaternion ring, No. 94

The [rank-eight paper](../manuscripts/revised/rank8.pdf) constructs a unitary associator for the former candidate A1. Its [integer certificate](../manuscripts/revised/verification/rank8/checks/a1.py) verifies the estimates used in the convergence proof. The construction realizes the [rank-20 modular data](../manuscripts/revised/verification/rank8/A1-centralizer.json) and the connected étale algebra. The modular data agree with [Anyon Atlas B20-02148](https://anyonatlas.org/data/B20-02148).

### R8_3_1154 is the Hecke dual H₄, No. 96

This ring was No. 95 in the first submission. It is a Morita dual of the positive Fibonacci Hecke category of type A₃ on a module with four simples. The [unitary source](../manuscripts/revised/rank7.tex#L14922-L14933) and [Chen, Ferrer, Hungar, Penneys and Sanford, Corollary 5.13](https://doi.org/10.1112/jlms.70532) give a unitary realization. Noncommutativity excludes a braiding.

[Earlier conditional calculation](../evidence/frontier/replay/current/r1154/CONDITIONAL_RANK7_ROUTE.md) · [Earlier quaternion center restrictions](../evidence/frontier/replay/current/r928/REPORT.md)

## General exclusion of R8_3_1768

Conjugation X tensor V tensor X* preserves the symmetry sign of a nondegenerate pivotal self-duality on V. Opposite-sign self-dual constituents must occur evenly. The exact R1768 product violates this condition. The general-complex conclusion retains the earlier sphericalization/Galois existence gate and complete center-domain theorem as explicit premises. All six required rational separation certificates replay over the complete allowed columns.

[Full proof](../evidence/frontier/replay/new/r1768/PALINDROMIC_EXCLUSION.md)

## The open census case R9_2_137

Full-column Galois symmetry and nine exact integral Verlinde bounds exclude the positive Tambara–Yamagami sign in a positive spherical representative. The negative sign retains a checked rational necessary-condition witness, not a categorification. The ring remains unresolved.

[Proof and precise gap](../evidence/frontier/replay/current/r137/NEW_RESULTS.md)

Necessary-condition witnesses and candidate algebras are not counted as categorical models. [Open census tensor](../site/dist/downloads/census-open-cases.py) · [Atlas](https://sebastienpalcoux.github.io/grothendieck-ring-classification/unresolved.html)

## Beyond the rank-eight census

[Theorem 38.10](../manuscripts/revised/rank8.pdf#page=292) gives No. 103 with dimension field of degree four and conductor forty. The [proof index](../manuscripts/revised/verification/rank8/PROOFS.md) identifies the change from v3 for each row. All earlier multiplication tables are unchanged.

The [catalogue](../manuscripts/revised/catalogues/rank8.json) includes 38 rings above multiplicity three. The former A2, A3 and A4 are now [No. 127 at multiplicity 15](../manuscripts/revised/verification/rank8/checks/a2.py), [No. 131 at multiplicity 21](../manuscripts/revised/verification/rank8/checks/a3.py) and [No. 134 at multiplicity 42](../manuscripts/revised/verification/rank8/checks/a4.py). No. 131 is a Morita dual of No. 127. No. 134 is the near-group ring C₇ + 42.

The 134 rings include 116 with a proper nontrivial fusion subcategory, 105 with a nonidentity invertible object and 35 noncommutative rings. Of the 62 rings with quadratic dimension field, nine are simple and commutative. Nos. 75–77 have odd field norm. Nos. 102, 121–124 and 128 have even field norm.

| Degree of the dimension field | Number of rings |
|---:|---:|
| 1 | 46 |
| 2 | 62 |
| 3 | 6 |
| 4 | 17 |
| 5 | 0 |
| 6 | 2 |
| 7 | 0 |
| 8 | 1 |

No. 98 has dimension 100 + 40√5 and maximum multiplicity four. [Theorem 59.17](../manuscripts/revised/rank8.pdf#page=425) identifies its ring in the unitary even part of [Liu’s fixed point planar algebra at N = 4](https://arxiv.org/pdf/1507.06030v3#page=50). A second construction starts with the [rank-ten rules of Xu](https://arxiv.org/pdf/1608.04119#page=9).

No. 129 is a noncommutative ring of maximum multiplicity 17. [Theorem 7.1(b) of the subfactor paper](../manuscripts/revised/rank8-subfactors/Seven_subfactors.pdf#page=17) constructs the bimodules over 1 + U₇. [Theorem 209.2](../manuscripts/revised/rank8.pdf#page=1011) identifies the ring, and [Theorem 210.1](../manuscripts/revised/rank8.pdf#page=1011) determines the rank-26 center shared with Nos. 124 and 128. See the [algebra calculation](../manuscripts/revised/rank8-subfactors/verification/q17.gp), [graph comparisons](../manuscripts/revised/verification/rank8/evenparts/README.md) and [three induction tables](../manuscripts/revised/verification/rank8/rank26.json). The [induction calculation](../manuscripts/revised/rank8.pdf#page=599) explains why the matrix label occurs twice.

[Table 2](../manuscripts/revised/verification/rank8/pending.tex) lists the thirteen degree-eight fields excluded in the even-norm case. The [conclusion](../manuscripts/revised/rank8.pdf#page=2155) shows that No. 48 is the unique ring with dimension field of degree eight.
