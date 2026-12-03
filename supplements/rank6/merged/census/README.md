# Rank-six census and current model registry

`rank6_models.json` is the current registry of all **61 realized based rings**, in the order of the book's complete model table. Each tensor uses the convention `N[i][j][k] = [X_i X_j : X_k]`, with unit index zero. Model descriptions and exact references match the merged manuscript. `rank6_models_round12.json` is an identical compatibility copy; its filename records the round in which the classification reached 61.

## Finite census and unrestricted result

| Exact maximum multiplicity | Raw census rings | Excluded | Realized | Unresolved |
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
| **Total through 9** | **25,421** | **25,362** | **59** | **0** |

Two models lie outside the multiplicity-nine census: the half-E6 extension of multiplicity 16, whose `atlas_id` is null, and `C5+40`, whose name is not a census ID. The unrestricted theorem gives **59 + 2 = 61**. No raw-census count is claimed for multiplicities 16 or 40.

The current realization count inside the census comprises 58 unitary models and the spherical non-pseudo-unitary ring `R6_2_124`.

## Files

- `census_through9.json.gz`: complete 25,421-ring census, including every full tensor and duality map.
- `rank6_tables.txt.gz`: the original compressed rank-six tensor archive.
- `current_realization_overlay.json`: current resolution of `R6_4_155` and `R6_8_1660`, with construction theorem labels and verifiers. The historical decision ledger is preserved under `../certification/inherited/`.
- `Round_12_Classification_Counts.json`: exact polynomial and rational-isolating-interval data for the 61-ring recount, including multiplicity, field-degree, duality and generator statistics.
- `C5_40_Fusion_Rules.json`: the new near-group multiplication tensor.
- `rank6_atlas_crosswalk.json`, `model_sources/`: the frozen 57-model census crosswalk and its original source registries. Their historical `unresolved` fields refer to the old snapshot, not the current theorem.
- `classified_rank6_tables.json`, `integral_census.json`: structural-sector inputs used by the manuscript's individual arguments.

## Exact identity check

From the parent directory:

```sh
python code/verify_census_overlay.py --output certification/new-census-check.json
```

This checks all seven packaged historical payload hashes, the complete census and ledger ID sets, the two status transitions, the non-pseudo-unitary exception and an explicit unit-preserving full-tensor isomorphism for every one of the 59 census models. It does not regenerate the census or rerun all exclusion arguments. Those source-completeness and inherited-exclusion claims retain their original provenance.
