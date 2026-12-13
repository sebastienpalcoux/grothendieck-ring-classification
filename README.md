# Grothendieck ring classification

## Unrestricted classifications in ranks two through seven

The [revised manuscripts](manuscripts/revised/README.md) give 133 based rings in ranks 2–7. The rank-six [98-page classification](manuscripts/revised/rank6.pdf) contains the four new constructions and is accompanied by a [separate paper on braidings, Morita equivalences and arithmetic](manuscripts/revised/rank6-companion.pdf). The [rank-seven classification](manuscripts/revised/rank7.pdf) gives 33 rings and includes all three noncommutative cases.

[PDFs, LaTeX and Hexagon packages](manuscripts/revised/README.md) · [Catalogue and reproducible checks](manuscripts/revised/README.md#data-and-verification)

The [rank-seven census through multiplicity five](manuscripts/rank7/README.md) records 28 unitary models. It incorporates the [two exclusions at multiplicity four](manuscripts/revised/rank7-obstruction.pdf).

<!-- current-frontier -->
**Current classification · 4 December 2026.** The merged rank-six book constructs R6_4_155 and R6_8_1660 and, as a Morita-theoretic consequence, R8_3_941. **Three cases remain unresolved in the repository's stated census ranges:** R8_3_928, R8_3_1154 and R9_2_137. The earlier R8_3_1768 general exclusion and all recorded restrictions on the remaining cases are retained. [Current realization overlay](data/rank6_merged_revision.json) · [Construction proofs and exact checks](supplements/rank6/merged/README.md).
<!-- /current-frontier -->

**Which low-rank fusion rings admit fusion categories over ℂ?**

[**Explore the atlas →**](https://sebastienpalcoux.github.io/grothendieck-ring-classification/) · [Theory and definitions](https://sebastienpalcoux.github.io/grothendieck-ring-classification/theory.html) · [Manuscripts](manuscripts/README.md) · [Open cases](https://sebastienpalcoux.github.io/grothendieck-ring-classification/unresolved.html) · [Verification](docs/VERIFY.md)

> **AI-generated research · independent verification pending.**
> Results and computations remain provisional. [Research status and verification scope](docs/PREPUBLICATION_REVIEW.md).

<a id="classification--what-is-decided"></a>

**26 October 2026 · rank twelve, multiplicity one.** All 632 supplied rings are decided: **480 excluded and 152 modeled**. Exactly **151 models are known unitary**; R12_1_623 has a complex/pseudo-unitary model with unitarity unproved. [Manuscript](publications/rank12/README.md) · [Proofs, ledger and replay](evidence/rank12_m1_20261026/README.md) · [All-rank count summary](data/classification_summary_all_ranks.csv).

## Classification at a glance

Ranks **2–7 have unrestricted classification claims**. The census column records the range of the released atlas data.

| Rank | Full census | General classification | Current conclusion |
|---:|---:|---:|---|
| 2 | Symbolic, all multiplicities | **Unrestricted theorem** | Exactly the rings `n = 0, 1` are realized. |
| 3 | Through 1,000 | **Unrestricted theorem** | Five realized rings: four at multiplicity 1 and one at 2; see the standalone sphericality and ring-classification proof. |
| 4 | Through 128 | **Unrestricted theorem** | Exactly 15 realized rings; every categorification is spherical; multiplicity at most 6. |
| 5 | Through 20 (historical census) | **Unrestricted theorem** | Exactly 17 rings, each with a unitary realization; sphericality and Galois pseudo-unitarity; sharp bounds μ ≤ 4 and FPdim ≤ 48 + 24√3. |
| 6 | Through 9 (historical census) | **Unrestricted theorem** | Exactly 61 realized rings; through 9: 25,362 excluded, 59 realized, none unresolved. Two further models have multiplicities 16 and 40. |
| 7 | Through 5 (bounded census) | **Unrestricted theorem** | Exactly 33 realized rings, including 28 through multiplicity five. The bounded census records 9,978 exclusions. |
| 8 | Through 3 | **Complete through 2**; multiplicity 3 partial | Through 3: 4,404 excluded, 94 realized, 2 unresolved. |
| 9 | Through 2 | **Complete through 1**; multiplicity 2 partial | Through 2: 2,148 excluded, 76 realized, [1 unresolved](https://sebastienpalcoux.github.io/grothendieck-ring-classification/unresolved.html?rank=9&m=2). |
| 10 | Multiplicity 1 | **Complete at multiplicity 1** | 136 excluded, 58 realized, 0 unresolved. |
| 11 | Multiplicity 1 | **Complete at multiplicity 1** | 155 excluded, 27 realized, 0 unresolved. |
| 12 | Through 1 | **Complete through 1** | 632 rings: 480 general exclusions, 152 modeled, none unresolved. 151 models are unitary; R12_1_623 is complex/pseudo-unitary, with unitarity unproved. |

**3 open cases.** General categorification remains undecided for these rings.
[Explore their status, invariants and research records](https://sebastienpalcoux.github.io/grothendieck-ring-classification/unresolved.html).

<details id="grothendieck-rings--known-realizations-at-each-exact-multiplicity">
<summary><strong>Known realizations at each exact multiplicity</strong></summary>

Multiplicity is the largest fusion coefficient. `≥` marks a lower bound where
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

The [earlier rank-five census through multiplicity twenty](supplements/rank5/README.md) is preserved separately: 40,999 inputs, 40,982 exclusions and 17 models.

## Read, inspect, reproduce

| Resource | Start here |
|---|---|
| **Rank-four theorem** | [Unrestricted classification and reading guide](manuscripts/rank4/README.md) |
| **Rank-five theorem** | [Unrestricted classification and reading guide](manuscripts/rank5/README.md) · [Exact replay](supplements/rank5/sharp/README.md) |
| **Rank-six theorem** | [Classification and companion](manuscripts/rank6/README.md) · [Exact replay](manuscripts/revised/verification/rank6-reproduction.zip) |
| **Rank-seven theorem** | [Unrestricted classification](manuscripts/revised/rank7.pdf) · [Exact replay](manuscripts/revised/verification/rank7-reproduction.zip) |
| **Rank-seven census** | [Corrected paper and source](manuscripts/rank7/README.md) · [Verification package](https://sebastienpalcoux.github.io/grothendieck-ring-classification/downloads/rank7-corrected-through-m5.zip) |
| Mathematics | [Manuscripts by rank](manuscripts/README.md) · [Current open tensors](data/current_remaining_cases.py) · [Historical October frontier report · PDF](manuscripts/frontier/Fusion_Ring_Frontier.pdf) |
| Data | [Current realization overlay](data/rank6_merged_revision.json) · [Publication identities](data/current_publication_revision.json) · [All fusion rings and enumeration](https://github.com/sebastienpalcoux/fusion-ring-census) |
| Computation | [Rank-nine M2 replay](evidence/rank9_m2_20261024/README.md) · [Rank-11 replay](evidence/rank11_m1_20261023/README.md) · [Earlier replay instructions](docs/VERIFY.md) · [Provenance](docs/PROVENANCE.md) |
| Project details | [Research updates, models, band tables and repository guide](docs/PROJECT_GUIDE.md) |
| Announcement & citation | [Historical four-page overview](announcements/hexagon-2026-10/Low_rank_Grothendieck_rings_announcement.pdf) · [Hexagon](https://hexagonmath.org/2610.00300) · [How to cite](https://sebastienpalcoux.github.io/grothendieck-ring-classification/#cite) |

The companion [Fusion Ring Census](https://github.com/sebastienpalcoux/fusion-ring-census)
enumerates based rings. This repository records their categorifications and exclusions.
