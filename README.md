# Grothendieck ring classification

Which based fusion rings occur as Grothendieck rings of complex fusion categories? The project records categorical realizations, exclusion proofs and open cases.

[**Explore the Atlas**](https://sebastienpalcoux.github.io/grothendieck-ring-classification/) · [Read the papers](manuscripts/revised/README.md) · [Forthcoming Hexagon versions](manuscripts/hexagon/README.md) · [Two independent papers](#independent-papers) · [Browse census records](https://sebastienpalcoux.github.io/grothendieck-ring-classification/records.html) · [Reproduce the checks](docs/VERIFY.md)

<a id="classification--what-is-decided"></a>

## Classification at a glance

The seven papers give **267 Grothendieck rings in ranks 2–8** up to based-ring isomorphism. The rank-eight manuscript by Sébastien Palcoux and Kai Wang gives **134 rings in rank eight** without a census, a bound on the fusion coefficients or a pivotality assumption. See the [main theorem](manuscripts/revised/rank8.pdf#page=3) and the [conclusion](manuscripts/revised/rank8.pdf#page=2158).

**Rank eight · 27 December 2026.** The [Fibonacci and semion model](https://sebastienpalcoux.github.io/grothendieck-ring-classification/constructions.html#Rank8-H40) is No. 103. Huixuan He identified the error that excluded it in [Hexagon v3](https://hexagonmath.org/2612.04377v3). See the [correction](docs/RANK8_CHANGES.md), the [proof index for every ring](manuscripts/revised/verification/rank8/PROOFS.md) and the [complete list of checks](manuscripts/revised/verification/rank8/checks/index.md). Complete human verification is pending.

| Rank | Rings | Classification | Companion papers and data |
|---:|---:|---|---|
| 2 | 2 | [PDF · 2 pages](manuscripts/revised/rank2.pdf) | |
| 3 | 5 | [PDF · 4 pages](manuscripts/revised/rank3.pdf) | |
| 4 | 15 | [PDF · 11 pages](manuscripts/revised/rank4.pdf) | [Catalogue](manuscripts/revised/catalogues/rank4.json) |
| 5 | 17 | [PDF · 27 pages](manuscripts/revised/rank5.pdf) | [Catalogue](manuscripts/revised/catalogues/rank5.json) |
| 6 | 61 | [PDF · 95 pages](manuscripts/revised/rank6.pdf) | [Braidings, Morita equivalences and arithmetic](manuscripts/revised/rank6-companion.pdf) · [Catalogue](manuscripts/revised/catalogues/rank6.json) |
| 7 | 33 | [PDF · 189 pages](manuscripts/revised/rank7.pdf) | [Hecke duals](manuscripts/revised/rank7-hecke.pdf) · [Spider](manuscripts/revised/rank7-spider.pdf) · [Two exclusions at multiplicity four](manuscripts/revised/rank7-obstruction.pdf) · [Catalogue](manuscripts/revised/catalogues/rank7.json) |
| **8** | **134** | [PDF · 2,211 pages](manuscripts/revised/rank8.pdf) | [TeX](manuscripts/revised/rank8.tex) · [Earlier Hexagon v3](https://hexagonmath.org/2612.04377v3) · [Catalogue](manuscripts/revised/catalogues/rank8.json) · [Code and certificates](manuscripts/revised/verification/rank8/README.md) · [Replay ZIP](manuscripts/revised/verification/rank8-reproduction.zip) |

The rank-six classification contains all four new constructions, including the quartic Morita pair and the near-group model C₅+40. The rank-seven classification includes three noncommutative rings. [LaTeX, submission ZIPs and verification packages](manuscripts/revised/README.md).

### Rank eight

[Table 1](manuscripts/revised/verification/rank8/models.tex) lists **99 commutative and 35 noncommutative rings**. Exactly 116 rings have a proper nontrivial fusion subcategory, 105 have a nonidentity invertible object and 54 admit a nontrivial faithful grading. The largest fusion coefficient is 42, attained only by the near-group ring C₇ + 42.

No. 98 has dimension 100 + 40√5 and maximum multiplicity four. [Theorem 59.17](manuscripts/revised/rank8.pdf#page=420) identifies its ring in the unitary even part of [Liu’s fixed point planar algebra at N = 4](https://arxiv.org/pdf/1507.06030v3#page=50). A second construction starts with the [rank-ten rules of Xu](https://arxiv.org/pdf/1608.04119#page=9).

[No. 103](https://sebastienpalcoux.github.io/grothendieck-ring-classification/?ring=Rank8-H40) has maximum multiplicity five and dimension field of conductor forty. [Theorem 38.10](manuscripts/revised/rank8.pdf#page=286) constructs a unitary category with two regular orbits over the product of Fibonacci and semion. The [exact calculation](manuscripts/revised/verification/rank8/checks/he40.py) verifies the pentagon equations for the [associator](manuscripts/revised/verification/rank8/checks/he40.json).

No. 129 is a noncommutative ring of maximum multiplicity 17. [Theorem 209.4](manuscripts/revised/rank8.pdf#page=1008) realizes it by bimodules over 1 + U₇. It shares its [rank-26 center](manuscripts/revised/rank8.pdf#page=1012) with Nos. 124 and 128. The [algebra calculation](manuscripts/revised/verification/rank8/checks/q17.gp) and the [three induction tables](manuscripts/revised/verification/rank8/rank26.json) give the details. The [induction calculation](manuscripts/revised/rank8.pdf#page=594) explains why the matrix label must be counted twice.

Of the 62 rings with quadratic dimension field, nine are simple and commutative. Nos. 75–77 have odd field norm. Nos. 102, 121–124 and 128 have even field norm.

All four candidates in the [first Hexagon submission](https://hexagonmath.org/2612.04377v1) now have unitary constructions. The numbers below refer to the revised table.

| Former candidate | No. | Maximum multiplicity | Construction and exact checks |
|---|---:|---:|---|
| A1 · [R8_3_928](https://sebastienpalcoux.github.io/grothendieck-ring-classification/case.html?id=R8_3_928) | 94 | 3 | [Unitary associator for the quaternion ring](manuscripts/revised/verification/rank8/checks/a1.py) |
| A2 | 127 | 15 | [Graph construction](manuscripts/revised/verification/rank8/checks/a2.py) |
| A3 | 131 | 21 | [Morita dual of No. 127 with a Fibonacci object](manuscripts/revised/verification/rank8/checks/a3.py) |
| A4 | 134 | 42 | [Near-group category C₇ + 42](manuscripts/revised/verification/rank8/checks/a4.py) |

[Table 2](manuscripts/revised/verification/rank8/pending.tex) lists the thirteen degree-eight fields excluded in the even-norm case. The [conclusion](manuscripts/revised/rank8.pdf#page=2158) shows that No. 48 is the unique ring with dimension field of degree eight.

<a id="extracted-manuscripts"></a>
<a id="independent-papers"></a>

### Two independent papers

#### [Local integrality and Brauer theory for modular categories](manuscripts/revised/local-integrality-brauer/Local_Integrality_and_Brauer_Theory.pdf)

All seven classifications use the local integrality theorem. The paper develops a block theory for modular categories, including defects, heights, induction and congruence bounds. The local character estimates in [§§5–6](manuscripts/revised/local-integrality-brauer/Local_Integrality_and_Brauer_Theory.pdf#page=13) apply in arbitrary rank.

85 pages · [LaTeX](manuscripts/revised/local-integrality-brauer/Local_Integrality_and_Brauer_Theory.tex) · [Computational supplement](manuscripts/revised/local-integrality-brauer/README.md) · [Complete ZIP](manuscripts/revised/local-integrality-brauer/Local_Integrality_and_Brauer_Theory.zip)

#### [New rank-eight fusion categories from new supertransitive subfactors](manuscripts/revised/rank8-subfactors/Four_subfactors.pdf)

Four finite-depth subfactors give five distinct rank-eight rings. The paper constructs the principal and dual principal graphs, determines supertransitivity and computes the fusion rules. The two even parts of the subfactor of index 4 + √2 give different rings.

19 pages · [LaTeX](manuscripts/revised/rank8-subfactors/Four_subfactors.tex) · [Graph drawings](manuscripts/revised/rank8-subfactors/figures/) · [Exact calculations](manuscripts/revised/rank8-subfactors/verification/README.md) · [Complete ZIP](manuscripts/revised/rank8-subfactors/Four_subfactors.zip)

## Census and open cases

The rank-eight proof is independent of the census. A [separate comparison](manuscripts/revised/catalogues/compare_rank8.py) matches [all 96 earlier Atlas profiles](manuscripts/revised/catalogues/rank8-atlas.json) to realized rings, including the quaternion ring above and [R8_3_1154](https://sebastienpalcoux.github.io/grothendieck-ring-classification/case.html?id=R8_3_1154), the Hecke dual H₄ (formerly No. 95, now No. 96). The census inputs are unchanged. Five further rank-seven rings and 38 further rank-eight rings lie above the indicated multiplicities.

| Rank | Multiplicity range | Outcome |
|---:|---|---|
| 7 | Through 5 | 9,978 excluded, 28 realized |
| 8 | Through 3 | 4,404 excluded, 96 realized |
| 9 | Through 2 | 2,148 excluded, 76 realized, 1 open case |
| 10 | Through 1 | 136 excluded, 58 realized |
| 11 | Through 1 | 155 excluded, 27 realized |
| 12 | Through 1 | 480 excluded, 152 realized |

<!-- current-frontier -->
**One case remains open in the released census ranges.** [R9_2_137](https://sebastienpalcoux.github.io/grothendieck-ring-classification/case.html?id=R9_2_137) · [Download its tensor](site/dist/downloads/census-open-cases.py) · [Proofs and open questions](docs/RESEARCH_STATUS.md).
<!-- /current-frontier -->

<details id="grothendieck-rings--known-realizations-at-each-exact-multiplicity">
<summary><strong>Known realizations at each exact multiplicity</strong></summary>

Multiplicity is the largest fusion coefficient. The counts in ranks 2–8 are exact, with zero at all omitted multiplicities. In higher ranks ≥ marks a lower bound and a dash indicates a multiplicity outside the reported range.

| Multiplicity | Rank 2 | Rank 3 | Rank 4 | Rank 5 | Rank 6 | Rank 7 | Rank 8 | Rank 9 | Rank 10 | Rank 11 | Rank 12 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 2 | 4 | 9 | 10 | 21 | 13 | 48 | 40 | 58 | 27 | 152 |
| 2 | 0 | 1 | 3 | 3 | 22 | 10 | 29 | ≥36 | — | — | — |
| 3 | 0 | 0 | 2 | 2 | 3 | 2 | 19 | — | — | — | — |
| 4 | 0 | 0 | 0 | 2 | 6 | 2 | 6 | — | — | — | — |
| 5 | 0 | 0 | 0 | 0 | 1 | 1 | 2 | — | — | — | — |
| 6 | 0 | 0 | 1 | 0 | 3 | 1 | 11 | — | — | — | — |
| 7 | 0 | 0 | 0 | 0 | 2 | 0 | 2 | — | — | — | — |
| 8 | 0 | 0 | 0 | 0 | 1 | 0 | 1 | — | — | — | — |
| 9 | 0 | 0 | 0 | 0 | 0 | 0 | 1 | — | — | — | — |
| 10 | 0 | 0 | 0 | 0 | 0 | 2 | 5 | — | — | — | — |
| 12 | 0 | 0 | 0 | 0 | 0 | 1 | 1 | — | — | — | — |
| 14 | 0 | 0 | 0 | 0 | 0 | 0 | 1 | — | — | — | — |
| 15 | 0 | 0 | 0 | 0 | 0 | 0 | 1 | — | — | — | — |
| 16 | 0 | 0 | 0 | 0 | 1 | 0 | 1 | — | — | — | — |
| 17 | 0 | 0 | 0 | 0 | 0 | 0 | 1 | — | — | — | — |
| 19 | 0 | 0 | 0 | 0 | 0 | 1 | 1 | — | — | — | — |
| 21 | 0 | 0 | 0 | 0 | 0 | 0 | 1 | — | — | — | — |
| 23 | 0 | 0 | 0 | 0 | 0 | 0 | 1 | — | — | — | — |
| 27 | 0 | 0 | 0 | 0 | 0 | 0 | 1 | — | — | — | — |
| 40 | 0 | 0 | 0 | 0 | 1 | 0 | 0 | — | — | — | — |
| 42 | 0 | 0 | 0 | 0 | 0 | 0 | 1 | — | — | — | — |

[Rank-eight counts and matches](manuscripts/revised/catalogues/rank8-atlas.json) · [Earlier census counts](data/grothendieck_counts.csv) · [Ranks 9–10 ledger](evidence/unresolved_retry_20261024/rank9_rank10_m1_ledger.csv) · [Rank-nine M2 ledger](evidence/frontier_20261027/rank9_m2_ledger.csv) · [Rank-11 ledger](evidence/rank11_m1_20261023/work/rank11/ledger.csv) · [Definitions and scope](docs/PROJECT_GUIDE.md#grothendieck-rings--known-realizations-at-each-exact-multiplicity)

</details>

<a id="read-the-mathematics"></a>
<a id="structure"></a>

## Read, inspect, reproduce

- **Mathematics.** [Manuscripts by rank](manuscripts/README.md) · [Definitions and conventions](https://sebastienpalcoux.github.io/grothendieck-ring-classification/theory.html) · [Construction catalogue](https://sebastienpalcoux.github.io/grothendieck-ring-classification/constructions.html)
- **Data and verification.** [Exact checks and their scope](docs/VERIFY.md) · [Case inventory](docs/CASE_INVENTORY.md) · [Source provenance](docs/PROVENANCE.md) · [Fusion-ring census](https://github.com/sebastienpalcoux/fusion-ring-census)
- **Earlier editions and citation.** [Project guide](docs/PROJECT_GUIDE.md) · [Hexagon overview](https://hexagonmath.org/2610.00300) · [Citation information](https://sebastienpalcoux.github.io/grothendieck-ring-classification/#cite)

> **Primarily AI-generated research.** Complete human verification is pending. The rank 2–5 classification proofs can be read by hand. The rank-six through rank-eight papers use exact finite calculations. [Research status and verification scope](https://sebastienpalcoux.github.io/grothendieck-ring-classification/review.html)
