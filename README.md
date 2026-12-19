# Grothendieck ring classification

Which based fusion rings occur as Grothendieck rings of complex fusion categories? The project records categorical realizations, exclusion proofs and open cases.

[**Explore the Atlas**](https://sebastienpalcoux.github.io/grothendieck-ring-classification/) · [Read the papers](manuscripts/revised/README.md) · [Browse census records](https://sebastienpalcoux.github.io/grothendieck-ring-classification/records.html) · [Reproduce the checks](docs/VERIFY.md)

<a id="classification--what-is-decided"></a>

## Classification at a glance

The unrestricted classification papers give **133 based rings in ranks 2–7**. Counts are up to based-ring isomorphism.

| Rank | Rings | Classification | Companion papers and data |
|---:|---:|---|---|
| 2 | 2 | [PDF · 2 pages](manuscripts/revised/rank2.pdf) | |
| 3 | 5 | [PDF · 4 pages](manuscripts/revised/rank3.pdf) | |
| 4 | 15 | [PDF · 11 pages](manuscripts/revised/rank4.pdf) | [Catalogue](manuscripts/revised/catalogues/rank4.json) |
| 5 | 17 | [PDF · 30 pages](manuscripts/revised/rank5.pdf) | [Catalogue](manuscripts/revised/catalogues/rank5.json) |
| 6 | 61 | [PDF · 98 pages](manuscripts/revised/rank6.pdf) | [Braidings, Morita equivalences and arithmetic](manuscripts/revised/rank6-companion.pdf) · [Catalogue](manuscripts/revised/catalogues/rank6.json) |
| 7 | 33 | [PDF · 200 pages](manuscripts/revised/rank7.pdf) | [Hecke duals](manuscripts/revised/rank7-hecke.pdf) · [Spider](manuscripts/revised/rank7-spider.pdf) · [Two exclusions at multiplicity four](manuscripts/revised/rank7-obstruction.pdf) · [Catalogue](manuscripts/revised/catalogues/rank7.json) |

The rank-six classification contains all four new constructions, including the quartic Morita pair and the near-group model C₅+40. The rank-seven classification includes three noncommutative rings. [LaTeX, submission ZIPs and verification packages](manuscripts/revised/README.md).

The [rank-eight sequel](manuscripts/revised/rank8.pdf) proves finiteness and gives **at least 127 rings**, including 33 noncommutative rings. It treats arbitrary multiplicities. The [tables](manuscripts/revised/catalogues/rank8.json) list the 127 constructions and four explicit open candidates separately. The remaining simple cases are discussed in the paper. [TeX](manuscripts/revised/rank8.tex) · [Exact checks](manuscripts/revised/verification/rank8/README.md).

## Census and open cases

The Atlas indexes individual records in the released census ranges. At rank seven it includes 28 realized rings through multiplicity five. The catalogue in the table above includes the five further models.

| Rank | Multiplicity range | Outcome |
|---:|---|---|
| 7 | Through 5 | 9,978 excluded, 28 realized |
| 8 | Through 3 | 4,404 excluded, 94 realized, 2 open cases |
| 9 | Through 2 | 2,148 excluded, 76 realized, 1 open case |
| 10 | Through 1 | 136 excluded, 58 realized |
| 11 | Through 1 | 155 excluded, 27 realized |
| 12 | Through 1 | 480 excluded, 152 realized |

<!-- current-frontier -->
The released census ranges have **3 open cases.** [R8_3_928](https://sebastienpalcoux.github.io/grothendieck-ring-classification/case.html?id=R8_3_928), [R8_3_1154](https://sebastienpalcoux.github.io/grothendieck-ring-classification/case.html?id=R8_3_1154) and [R9_2_137](https://sebastienpalcoux.github.io/grothendieck-ring-classification/case.html?id=R9_2_137). [Open-case directory and tensors](https://sebastienpalcoux.github.io/grothendieck-ring-classification/unresolved.html).
<!-- /current-frontier -->

<details id="grothendieck-rings--known-realizations-at-each-exact-multiplicity">
<summary><strong>Known realizations at each exact multiplicity</strong></summary>

Multiplicity is the largest fusion coefficient. Ranks 2–7 use the unrestricted manuscript lists in this table. `≥` marks a lower bound where
general categorification remains open; a dash marks an unanalyzed band.

| Multiplicity | Rank 2 | Rank 3 | Rank 4 | Rank 5 | Rank 6 | Rank 7 | Rank 8 | Rank 9 | Rank 10 | Rank 11 | Rank 12 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 2 | 4 | 9 | 10 | 21 | 13 | 48 | 40 | 58 | 27 | 152 |
| 2 | 0 | 1 | 3 | 3 | 22 | 10 | 29 | ≥36 | — | — | — |
| 3 | 0 | 0 | 2 | 2 | 3 | 2 | ≥17 | — | — | — | — |
| 4 | 0 | 0 | 0 | 2 | 6 | 2 | — | — | — | — | — |
| 5 | 0 | 0 | 0 | 0 | 1 | 1 | — | — | — | — | — |
| 6 | 0 | 0 | 1 | 0 | 3 | 1 | — | — | — | — | — |
| 7 | 0 | 0 | 0 | 0 | 2 | — | — | — | — | — | — |
| 8 | 0 | 0 | 0 | 0 | 1 | — | — | — | — | — | — |
| 10 | 0 | 0 | 0 | 0 | 0 | 2 | — | — | — | — | — |
| 12 | 0 | 0 | 0 | 0 | 0 | 1 | — | — | — | — | — |
| 16 | 0 | 0 | 0 | 0 | 1 | — | — | — | — | — | — |
| 19 | 0 | 0 | 0 | 0 | 0 | 1 | — | — | — | — | — |
| 40 | 0 | 0 | 0 | 0 | 1 | — | — | — | — | — | — |

[Ranks 2–8 counts](data/grothendieck_counts.csv) · [Ranks 9–10 ledger](evidence/unresolved_retry_20261024/rank9_rank10_m1_ledger.csv) · [Rank-nine M2 ledger](evidence/frontier_20261027/rank9_m2_ledger.csv) · [Rank-11 ledger](evidence/rank11_m1_20261023/work/rank11/ledger.csv) · [Definitions and scope](docs/PROJECT_GUIDE.md#grothendieck-rings--known-realizations-at-each-exact-multiplicity)

</details>

<a id="read-the-mathematics"></a>
<a id="structure"></a>

## Read, inspect, reproduce

- **Mathematics.** [Manuscripts by rank](manuscripts/README.md) · [Definitions and conventions](https://sebastienpalcoux.github.io/grothendieck-ring-classification/theory.html) · [Construction catalogue](https://sebastienpalcoux.github.io/grothendieck-ring-classification/constructions.html)
- **Data and verification.** [Exact checks and their scope](docs/VERIFY.md) · [Case inventory](docs/CASE_INVENTORY.md) · [Source provenance](docs/PROVENANCE.md) · [Fusion-ring census](https://github.com/sebastienpalcoux/fusion-ring-census)
- **Earlier editions and citation.** [Project guide](docs/PROJECT_GUIDE.md) · [Hexagon overview](https://hexagonmath.org/2610.00300) · [Citation information](https://sebastienpalcoux.github.io/grothendieck-ring-classification/#cite)

> **Primarily AI-generated research.** Complete human verification is pending. The rank 2–5 classification proofs can be read by hand. The rank-six and rank-seven proofs use exact finite calculations. [Research status and verification scope](https://sebastienpalcoux.github.io/grothendieck-ring-classification/review.html)
