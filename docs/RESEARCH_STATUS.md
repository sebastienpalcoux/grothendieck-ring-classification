# Current research frontier

**Rank eight · [Hexagon v2](https://hexagonmath.org/2612.04377v2) · 20 December 2026.** The [revised paper](../manuscripts/revised/rank8.pdf) realizes all four candidates of the [first Hexagon submission](https://hexagonmath.org/2612.04377v1), bringing the list to 131 rings. Only simple commutative rings of even field norm in degrees four and eight remain to be classified. **R9_2_137 is the only open case in the released census ranges.** [Open census tensor](../site/dist/downloads/census-open-cases.py)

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

This ring was No. 95 in the first submission. It is a Morita dual of the positive Fibonacci Hecke category of type A₃ on a module with four simples. The [unitary source](../manuscripts/revised/rank7.tex#L15575-L15586) and [Chen, Ferrer, Hungar, Penneys and Sanford, Corollary 5.13](https://doi.org/10.1112/jlms.70532) give a unitary realization. Noncommutativity excludes a braiding.

[Earlier conditional calculation](../evidence/frontier/replay/current/r1154/CONDITIONAL_RANK7_ROUTE.md) · [Earlier quaternion center restrictions](../evidence/frontier/replay/current/r928/REPORT.md)

## General exclusion of R8_3_1768

Conjugation X tensor V tensor X* preserves the symmetry sign of a nondegenerate pivotal self-duality on V. Opposite-sign self-dual constituents must occur evenly. The exact R1768 product violates this condition. The general-complex conclusion retains the earlier sphericalization/Galois existence gate and complete center-domain theorem as explicit premises. All six required rational separation certificates replay over the complete allowed columns.

[Full proof](../evidence/frontier/replay/new/r1768/PALINDROMIC_EXCLUSION.md)

## The open census case R9_2_137

Full-column Galois symmetry and nine exact integral Verlinde bounds exclude the positive Tambara–Yamagami sign in a positive spherical representative. The negative sign retains a checked rational necessary-condition witness, not a categorification. The ring remains unresolved.

[Proof and precise gap](../evidence/frontier/replay/current/r137/NEW_RESULTS.md)

Necessary-condition witnesses and candidate algebras are not counted as categorical models. [Open census tensor](../site/dist/downloads/census-open-cases.py) · [Atlas](https://sebastienpalcoux.github.io/grothendieck-ring-classification/unresolved.html)

## Beyond the rank-eight census

The [catalogue](../manuscripts/revised/catalogues/rank8.json) includes 35 rings above multiplicity three. The former A2, A3 and A4 are now [No. 125 at multiplicity 15](../manuscripts/revised/verification/rank8/checks/a2.py), [No. 128 at multiplicity 21](../manuscripts/revised/verification/rank8/checks/a3.py) and [No. 131 at multiplicity 42](../manuscripts/revised/verification/rank8/checks/a4.py). No. 128 is a Morita dual of No. 125. No. 131 is the near-group ring C₇ + 42.

The paper classifies all 114 rings with a proper nontrivial fusion subcategory, including the 103 with a nonidentity invertible object. It also classifies all 34 noncommutative rings and all 60 rings of quadratic dimension field. Among the nine simple commutative quadratic rings, Nos. 75 and 76 have norm 2025 and No. 77 has norm 2597. The remaining six have even norm. Corollaries 228.2 and 275.2 give the complete list. [Table 2](../manuscripts/revised/verification/rank8/pending.tex) records what remains for exhaustiveness. There is no individual unresolved rank-eight candidate.

| Dimension field degree | Remaining possibility |
|---:|---|
| 4 | Without a positive conjugate both character orders must be commutative, and the middle conductor is at most 4,095. |
| 4 | With a positive conjugate the global Frobenius–Perron dimension exceeds $10^{200}$. The complementary formal codegrees comprise two rational lengths and one pair of distinct quadratic conjugates. |
| 8 | A positive conjugate is forced. At most thirteen fields remain and the maximum fusion multiplicity exceeds $2^{507}$. |
