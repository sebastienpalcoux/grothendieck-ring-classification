# Rank-six classification and verification

[Current single-source book](../../manuscripts/rank6.pdf) · [TeX](../../manuscripts/rank6.tex) · [Reading guide](../../manuscripts/rank6/README.md) · [Merged replay package](merged/README.md)

**4 December 2026 · 61 realized based rings, with no unresolved rank-six case.** The complete classification is unrestricted in multiplicity. The historical multiplicity-nine census contains **25,421 rings: 25,362 exclusions and 59 realizations**. The multiplicity-sixteen half-E6 extension and multiplicity-forty near-group ring C5+40 are outside that bounded census.

| Exact multiplicity | Census rings | General exclusions | Models | Open |
|---:|---:|---:|---:|---:|
| 1 | 39 | 18 | 21 | 0 |
| 2 | 154 | 132 | 22 | 0 |
| 3 | 384 | 381 | 3 | 0 |
| 4 | 872 | 866 | 6 | 0 |
| 5 | 1,582 | 1,581 | 1 | 0 |
| 6 | 2,768 | 2,765 | 3 | 0 |
| 7 | 3,814 | 3,812 | 2 | 0 |
| 8 | 6,999 | 6,998 | 1 | 0 |
| 9 | 8,809 | 8,809 | 0 | 0 |
| **Bounded census** | **25,421** | **25,362** | **59** | **0** |
| 16 | Outside census | — | 1 | 0 in the categorical classification |
| 40 | Outside census | — | 1 | 0 in the categorical classification |

There are 58 unitary models and one non-pseudo-unitary model within the census; both additional models are unitary. R6_2_124 has no pseudo-unitary categorification. A realization proves the existence of at least one category, not uniqueness or unitarity of every categorification.

## New constructions and current evidence

R6_4_155 is realized by the explicit dual-pair Klein construction. R6_8_1660 is realized by the Ising/half-E6 Morita construction, which also realizes R8_3_941. The half-E6 extension and C5+40 have explicit reconstruction data in the final chapter of the book. The [current census overlay](merged/census/current_realization_overlay.json) changes the two former rank-six open cases while preserving the original ledger and certificate bytes.

The [merged code guide](merged/code/README.md) distinguishes the full sphericality driver, selected classification checks, registry comparisons and the complete exact C5+40 reconstruction. The [certification guide](merged/certification/README.md) separates fresh checks from inherited evidence. All mathematical proofs and printed coefficient tables remain in the book.

## Replaying the inherited exclusions

The original 25,362 exclusion verdicts remain supported by the source-bound October campaign. To repeat its documented route from the repository root:

```bash
python3 tools/restore_data.py
python3 -m pip install -r supplements/rank6/requirements.txt
python3 evidence/correctness_20261025/replay_rank6.py \
  --output-dir /tmp/rank6-historical-complete --jobs 2
```

Read the [correction guide](../../evidence/correctness_20261025/README.md) for the complete campaign's scope, seven backend retries and eleven multiplicity-nine completion proofs. The merge did not re-enumerate the raw census or rerun every historical exclusion. Current positive model comparisons are replayed separately with `merged/code/verify_census_overlay.py`.

## Historical sources

The [bounded census manuscript](../../manuscripts/rank6/papers/manuscript.pdf), [published sphericality source](../../manuscripts/rank6/sphericality/Sphericality_in_Rank_Six.tex), and their original evidence remain unchanged. The current book incorporates the full sphericality proof. **Hexagon 2611.01078 has not been updated.**

The census is pinned to [revision 2a340871242879665fa7ba2b01fa15b8bdeaada3](https://github.com/sebastienpalcoux/fusion-ring-census/tree/2a340871242879665fa7ba2b01fa15b8bdeaada3). Its completeness comes from that source; the import separately checks validity, distinctness and exact correspondence. `data/decisions.json` remains the historical ledger; apply the current realization overlay for the present result.

GPT-6.2 Astra assisted with the research. Complete human verification is pending, and the results should be treated with caution. Passing programs establish their stated finite checks and do not replace the categorical arguments.
