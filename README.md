# Grothendieck ring classification

Which based fusion rings occur as Grothendieck rings of complex fusion categories? The project records categorical realizations, exclusion proofs and open cases.

[**Explore the Atlas**](https://sebastienpalcoux.github.io/grothendieck-ring-classification/) · [Read the papers](manuscripts/revised/README.md) · [Browse census records](https://sebastienpalcoux.github.io/grothendieck-ring-classification/records.html) · [Reproduce the checks](docs/VERIFY.md)

<a id="classification--what-is-decided"></a>

## Classification at a glance

The papers classify **133 rings in ranks 2–7** and establish **at least 127 in rank 8**. All counts are up to based-ring isomorphism. The [rank-eight manuscript](manuscripts/revised/rank8.pdf) proves finiteness without a multiplicity bound. Its classification remains open.

| Rank | Rings | Classification | Companion papers and data |
|---:|---:|---|---|
| 2 | 2 | [PDF · 2 pages](manuscripts/revised/rank2.pdf) | |
| 3 | 5 | [PDF · 4 pages](manuscripts/revised/rank3.pdf) | |
| 4 | 15 | [PDF · 11 pages](manuscripts/revised/rank4.pdf) | [Catalogue](manuscripts/revised/catalogues/rank4.json) |
| 5 | 17 | [PDF · 30 pages](manuscripts/revised/rank5.pdf) | [Catalogue](manuscripts/revised/catalogues/rank5.json) |
| 6 | 61 | [PDF · 98 pages](manuscripts/revised/rank6.pdf) | [Braidings, Morita equivalences and arithmetic](manuscripts/revised/rank6-companion.pdf) · [Catalogue](manuscripts/revised/catalogues/rank6.json) |
| 7 | 33 | [PDF · 200 pages](manuscripts/revised/rank7.pdf) | [Hecke duals](manuscripts/revised/rank7-hecke.pdf) · [Spider](manuscripts/revised/rank7-spider.pdf) · [Two exclusions at multiplicity four](manuscripts/revised/rank7-obstruction.pdf) · [Catalogue](manuscripts/revised/catalogues/rank7.json) |
| **8** | **≥127** | [PDF · 1,192 pages](manuscripts/revised/rank8.pdf) | [TeX](manuscripts/revised/rank8.tex) · [Catalogue](manuscripts/revised/catalogues/rank8.json) · [Code and certificates](manuscripts/revised/verification/rank8/README.md) · [Replay ZIP](manuscripts/revised/verification/rank8-reproduction.zip) |

The rank-six classification contains all four new constructions, including the quartic Morita pair and the near-group model C₅+40. The rank-seven classification includes three noncommutative rings. [LaTeX, submission ZIPs and verification packages](manuscripts/revised/README.md).

### Rank eight

[Table 1](manuscripts/revised/verification/rank8/models.tex) gives **94 commutative and 33 noncommutative rings**. Of these, 95 have maximum fusion multiplicity at most three and 32 have higher multiplicity. [Table 2](manuscripts/revised/verification/rank8/pending.tex) records four explicit open candidates. Additional simple commutative rings of even norm in degrees four and eight remain possible.

| Candidate | Maximum multiplicity | Reduction in the paper |
|---|---:|---|
| A1 · [R8_3_928](https://sebastienpalcoux.github.io/grothendieck-ring-classification/case.html?id=R8_3_928) | 3 | [Rank-20 modular data](manuscripts/revised/verification/rank8/A1-centralizer.json) and algebra |
| A2 | 15 | [Rank-36 modular data](manuscripts/revised/verification/rank8/A23-centralizer.json) and algebra |
| A3 | 21 | A second algebra for the same rank-36 data |
| A4 · C₇ + 42 | 42 | Rank-22 modular category and algebra |

**Change in the Atlas.** **[R8_3_1154](https://sebastienpalcoux.github.io/grothendieck-ring-classification/case.html?id=R8_3_1154) is unitarily realized** by the Hecke dual H₄ in row 95 ([Theorem 26.1, p. 193](manuscripts/revised/rank8.pdf#page=193)). **[R8_3_928](https://sebastienpalcoux.github.io/grothendieck-ring-classification/case.html?id=R8_3_928) remains open** as A1. The [96 basis maps](manuscripts/revised/catalogues/rank8-atlas.json) and [independent comparison](manuscripts/revised/catalogues/compare_rank8.py) identify the earlier Atlas profiles with the new tables. The comparison is separate from the proof. The [unitary Hecke source](manuscripts/revised/rank7.tex#L15575-L15586) and [Corollary 5.13 of Chen et al.](https://doi.org/10.1112/jlms.70532) give a unitary realization of H₄.

## Census and open cases

The following counts cover just the indicated multiplicities. In rank seven, five more rings occur above the census range. In rank eight the earlier ledger had 94 realizations and two open cases. The figures below include H₄.

| Rank | Multiplicity range | Outcome |
|---:|---|---|
| 7 | Through 5 | 9,978 excluded, 28 realized |
| 8 | Through 3 | 4,404 excluded, 95 realized, 1 open case |
| 9 | Through 2 | 2,148 excluded, 76 realized, 1 open case |
| 10 | Through 1 | 136 excluded, 58 realized |
| 11 | Through 1 | 155 excluded, 27 realized |
| 12 | Through 1 | 480 excluded, 152 realized |

<!-- current-frontier -->
**Two cases remain open in the released census ranges.** [R8_3_928](https://sebastienpalcoux.github.io/grothendieck-ring-classification/case.html?id=R8_3_928) and [R9_2_137](https://sebastienpalcoux.github.io/grothendieck-ring-classification/case.html?id=R9_2_137). The other three explicit rank-eight candidates lie beyond the census. [Download both open census tensors](site/dist/downloads/census-open-cases.py) · [Proofs and open questions](docs/RESEARCH_STATUS.md).
<!-- /current-frontier -->

<details id="grothendieck-rings--known-realizations-at-each-exact-multiplicity">
<summary><strong>Known realizations at each exact multiplicity</strong></summary>

Multiplicity is the largest fusion coefficient. Ranks 2–8 use the manuscript tables. The sign ≥ marks lower bounds. A dash indicates a multiplicity with no reported count. In rank eight, 48 and 29 are exact within the classified census range. Counts from multiplicity three onward are lower bounds.

| Multiplicity | Rank 2 | Rank 3 | Rank 4 | Rank 5 | Rank 6 | Rank 7 | Rank 8 | Rank 9 | Rank 10 | Rank 11 | Rank 12 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 2 | 4 | 9 | 10 | 21 | 13 | 48 | 40 | 58 | 27 | 152 |
| 2 | 0 | 1 | 3 | 3 | 22 | 10 | 29 | ≥36 | — | — | — |
| 3 | 0 | 0 | 2 | 2 | 3 | 2 | ≥18 | — | — | — | — |
| 4 | 0 | 0 | 0 | 2 | 6 | 2 | ≥5 | — | — | — | — |
| 5 | 0 | 0 | 0 | 0 | 1 | 1 | ≥1 | — | — | — | — |
| 6 | 0 | 0 | 1 | 0 | 3 | 1 | ≥11 | — | — | — | — |
| 7 | 0 | 0 | 0 | 0 | 2 | 0 | ≥2 | — | — | — | — |
| 8 | 0 | 0 | 0 | 0 | 1 | 0 | ≥1 | — | — | — | — |
| 9 | 0 | 0 | 0 | 0 | 0 | 0 | ≥1 | — | — | — | — |
| 10 | 0 | 0 | 0 | 0 | 0 | 2 | ≥5 | — | — | — | — |
| 12 | 0 | 0 | 0 | 0 | 0 | 1 | ≥1 | — | — | — | — |
| 14 | 0 | 0 | 0 | 0 | 0 | 0 | ≥1 | — | — | — | — |
| 16 | 0 | 0 | 0 | 0 | 1 | 0 | ≥1 | — | — | — | — |
| 19 | 0 | 0 | 0 | 0 | 0 | 1 | ≥1 | — | — | — | — |
| 23 | 0 | 0 | 0 | 0 | 0 | 0 | ≥1 | — | — | — | — |
| 27 | 0 | 0 | 0 | 0 | 0 | 0 | ≥1 | — | — | — | — |
| 40 | 0 | 0 | 0 | 0 | 1 | 0 | — | — | — | — | — |

[Rank-eight counts and matches](manuscripts/revised/catalogues/rank8-atlas.json) · [Earlier census counts](data/grothendieck_counts.csv) · [Ranks 9–10 ledger](evidence/unresolved_retry_20261024/rank9_rank10_m1_ledger.csv) · [Rank-nine M2 ledger](evidence/frontier_20261027/rank9_m2_ledger.csv) · [Rank-11 ledger](evidence/rank11_m1_20261023/work/rank11/ledger.csv) · [Definitions and scope](docs/PROJECT_GUIDE.md#grothendieck-rings--known-realizations-at-each-exact-multiplicity)

</details>

<a id="read-the-mathematics"></a>
<a id="structure"></a>

## Read, inspect, reproduce

- **Mathematics.** [Manuscripts by rank](manuscripts/README.md) · [Definitions and conventions](https://sebastienpalcoux.github.io/grothendieck-ring-classification/theory.html) · [Construction catalogue](https://sebastienpalcoux.github.io/grothendieck-ring-classification/constructions.html)
- **Data and verification.** [Exact checks and their scope](docs/VERIFY.md) · [Case inventory](docs/CASE_INVENTORY.md) · [Source provenance](docs/PROVENANCE.md) · [Fusion-ring census](https://github.com/sebastienpalcoux/fusion-ring-census)
- **Earlier editions and citation.** [Project guide](docs/PROJECT_GUIDE.md) · [Hexagon overview](https://hexagonmath.org/2610.00300) · [Citation information](https://sebastienpalcoux.github.io/grothendieck-ring-classification/#cite)

> **Primarily AI-generated research.** Complete human verification is pending. The rank 2–5 classification proofs can be read by hand. The rank-six through rank-eight papers use exact finite calculations. [Research status and verification scope](https://sebastienpalcoux.github.io/grothendieck-ring-classification/review.html)
