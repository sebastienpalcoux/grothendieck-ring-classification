# Rank-eight current supplement

**28 December 2026.** All 4,500 rings in the published rank-eight census through multiplicity three have a decision. There are **4,404 general exclusions and 96 unitary realizations**.

| Exact multiplicity | Rings | General exclusions | Unitary models | Open |
|---:|---:|---:|---:|---:|
| 1 | 96 | 48 | 48 | 0 |
| 2 | 877 | 848 | 29 | 0 |
| 3 | 3,527 | 3,508 | 19 | 0 |
| **Total** | **4,500** | **4,404** | **96** | **0** |

The [joint paper](../../manuscripts/revised/rank8.pdf) classifies [134 distinct rings](../../manuscripts/revised/catalogues/rank8.json), with 38 above the census limit. Complete human verification is pending.

| Paper row | Earlier label or Atlas profile | Construction |
|---:|---|---|
| 94 | A1 · [R8_3_928](https://sebastienpalcoux.github.io/grothendieck-ring-classification/case.html?id=R8_3_928) | [Quaternion ring by a unitary associator](../../manuscripts/revised/rank8.pdf#page=1294) |
| 96 | [R8_3_1154](https://sebastienpalcoux.github.io/grothendieck-ring-classification/case.html?id=R8_3_1154) | [Fibonacci Hecke dual H₄](../../manuscripts/revised/rank8.pdf#page=217) |
| 98 | [Rank8-D10P](https://sebastienpalcoux.github.io/grothendieck-ring-classification/?ring=Rank8-D10P) | [Liu’s fixed point planar algebra and the symmetric square](../../manuscripts/revised/rank8.pdf#page=425) |
| 103 | [Rank8-H40](https://sebastienpalcoux.github.io/grothendieck-ring-classification/?ring=Rank8-H40) | [Two regular orbits over Fibonacci and semion](../../manuscripts/revised/rank8.pdf#page=292) · [Certificate](../../manuscripts/revised/verification/rank8/checks/he40.py) |
| 127 | A2 | [Unitary graph construction for ℛ₁₅](../../manuscripts/revised/rank8.pdf#page=1307) |
| 129 | [Rank8-Q17](https://sebastienpalcoux.github.io/grothendieck-ring-classification/?ring=Rank8-Q17) | [Bimodules over 1 + U₇, with the same center as Nos. 124 and 128](../../manuscripts/revised/rank8.pdf#page=1011) |
| 131 | A3 | [Morita dual of ℛ₁₅](../../manuscripts/revised/rank8.pdf#page=1312) |
| 134 | A4 | [Near-group category C₇ + 42](../../manuscripts/revised/rank8.pdf#page=1331) |

The [subfactor paper](../../manuscripts/revised/rank8-subfactors/Seven_subfactors.pdf) constructs the eight models in rows 102, 121–124, 128, 129 and 133. The [identification and center checks](../../manuscripts/revised/verification/rank8/evenparts/README.md) accompany §§184 and 208–210.

The [verification package](../../manuscripts/revised/verification/rank8/README.md) accompanies the census-free proofs. A separate comparison gives the [96 Atlas basis maps](../../manuscripts/revised/catalogues/rank8-atlas.json). Run `python3 manuscripts/revised/catalogues/compare_rank8.py` from the repository root to check all 49,152 structure constants against the earlier profiles. The [model guide](../../site/dist/data/rank8_models.json) keeps the original supplementary identifiers and gives the current manuscript row in the `number` field.

The [merged rank-six book](../../manuscripts/rank6.pdf) constructs R8_3_941, now row 93. The [rank-six realization overlay](../../data/rank6_merged_revision.json) and [exact reconstruction checks](../rank6/merged/README.md) document the identification. The exclusions of R8_3_1768 and R8_3_436 still apply.

The [earlier rank-eight manuscript](../../manuscripts/rank8/paper/rank8.pdf) and the ledgers and receipts below record their respective historical stages.

<details><summary>Historical method notes, counts and replay receipts</summary>

The following text and tables record the earlier verification stages. Their former open-case statements are superseded by the current summary above. Historical inputs and receipts remain unchanged.

# Rank-8 Grothendieck rings through multiplicity 3

For the current audited checkout, run `python3 tools/verify_audit_revision.py`. Full historical replay uses `python3 tools/verify_current_publication.py --historical`, which exports the pinned pre-audit Git snapshot. Earlier stage-specific commands below apply inside their corresponding immutable archives, with their original hypotheses.

The rank-eight multiplicity-three continuation addresses all 3,527 supplied exact-multiplicity-three rings: 3,508 general exclusions, 16 models and 3 unresolved cases. Every recorded model admits a unitary realization. The three remaining rank-eight rings retain unresolved status for general complex categorification. R8_3_436 has an independent general exclusion.

The rank-seven multiplicity-five continuation addresses all 5,805 supplied exact-multiplicity-five rings: 5,804 general exclusions, 1 realization and 0 unresolved cases. The classification of the supplied census is complete through multiplicity 5. The new realization R7_5_5678 is Rep(AGL(1,7)).

> **AI-generated research · independent verification pending.** Treat these
> results, proofs, code and data with caution. They have not yet been
> independently verified by human experts or formalized in Lean. Automated
> checks establish only their stated computational scope.

The authoritative decision ledger is `evidence/frontier/rank8_ledger.json`, restored by `python3 tools/restore_data.py`. Classification is complete through multiplicity 2. Multiplicity 3 has unresolved classification records.

| Exact multiplicity | Rings | General exclusions | Unitary models | Open |
|---:|---:|---:|---:|---:|
| 1 | 96 | 48 | 48 | 0 |
| 2 | 877 | 848 | 29 | 0 |
| 3 | 3,527 | 3,508 | 16 | 3 |
| **Total** | **4,500** | **4,404** | **93** | **3** |

[Manuscript source](../../manuscripts/rank8/paper/rank8.tex) · [PDF](../../manuscripts/rank8/paper/rank8.pdf) · [Research status](../../docs/RESEARCH_STATUS.md)

From the repository root:

```bash
python3 tools/restore_data.py
python3 tools/verify_current_publication.py --historical
python3 -O tools/verify_current_publication.py --historical
```

The history option checks source-bound dependencies in isolated compatible
snapshots. These continuation checks do not replace the complete base-certificate
loops in the [full replay guide](../../evidence/prepublication_20261017/FULL_REPLAY.md).
Use normal Python for assertion-based checkers. Positive counts in an incomplete
band are lower bounds; a timeout or surviving necessary system proves no exclusion.
See [verification scope](../../docs/PREPUBLICATION_REVIEW.md).

## Multiplicity-three continuation

Run the original M3 source-bound replay with Python 3.12 and a C++17 compiler:

```bash
python3 -m pip install -r supplements/rank7/requirements-m5.txt
python3 supplements/rank8/software/verify_m3_continuation.py --output frontier-validation/baseline_normal.json
python3 -O supplements/rank8/software/verify_m3_continuation.py --output frontier-validation/baseline_optimized.json
```

Both full receipts bind the baseline decisions and explicit models to the preserved source files and proof implementation. `--metadata-only` checks those bindings without replaying mathematics. The M3 archive preserves the repository-relative dependency tree. Historical rank-eight data and decisions remain immutable; they are separate inputs to this continuation. Scoped unitary obstructions and unsuccessful searches do not establish general nonexistence.

## Further rank-eight frontier investigation

The historical frontier stage recorded 25 further general exclusions among the original 34 unresolved M3 cases. Subsequent construction and research stages leave 3 current questions. The original M3 ledger, proof inputs and full receipts are unchanged. The current ledger is `evidence/frontier/rank8_ledger.json`.

Canonical normal and optimized frontier replays each passed all 108 checks. These receipts cover the historical frontier stage. Fresh replay after extraction from the publication archive is deferred.

Replay the original M3 package using the isolated outputs above, preserving its frozen receipts, then replay the continuation separately:

```bash
python3 tools/verify_rank8_frontier.py
python3 -O tools/verify_rank8_frontier.py
```

The new receipts bind accepted decisions and exact computations. The source-bound per-ring research inventory is `evidence/frontier/rank8_research_audit.json`. Construction-family exclusions and feasible necessary-condition witnesses have explicit scopes; neither establishes an exotic category.

## Generalized Haagerup construction and further restrictions

R8_3_721 is realized by the inherited 1+rho Q-system Morita dual of the C2 de-equivariantization of GH(C8). Exact rank and coefficient bounds, followed by a direct exhaustive fusion completion, identify its entire based ring without assuming census completeness. The earlier center-action analysis leaves three necessary R8_3_1154 patterns. These results are in evidence/rank8_next_20261021/; the later R8_3_65 general exclusion is in evidence/rank8_research_20261022/.

The integrated rank-eight article includes the new construction and restrictions. Categorical arguments, targeted mathematical replay receipts and independent reconstructions are in `evidence/rank8_next_20261021/`. The original frontier ledger, audit and completed replay receipts remain unchanged.

The following commands validate the accepted overlay metadata; they do not repeat the targeted mathematical checks:

```bash
python3 tools/rank8_next.py --check
python3 -O tools/rank8_next.py --check
```

A separately reviewed Galois follow-up reduces the 36 retained R8_3_1154 pair histograms to 25 across the same three center patterns. Its proof and exact replay are in `evidence/rank8_postpublication_20261021/r1154_galois_review/`; the ring remains unresolved.

## General exclusion of R8_3_3472

R8_3_3472 admits no fusion categorification over the complex numbers. The sphericalization and Galois reduction covers general complex categories; complete center-frame and twist-orbit domains reduce the remaining case to 628 exact equations in 572 integer variables. A certificate of 1648 rational bound deductions and a final strictly positive separating gap proves infeasibility, with two independent exact checkers. The proof and reproducible certificate are in evidence/r3472_exclusion_20261022/. This complete obstruction supersedes the earlier feasible necessary systems and conditional Morita restrictions for R3472. R8_3_982 remains unitarily realized by the neutral triality component of the exceptional E21 chiral fusion category, with all 512 canonical fusion coefficients identified exactly. Four rank-eight general categorification questions remain: R8_3_928, R8_3_941, R8_3_1154 and R8_3_1768. Every hypothetical categorification of these four rings admits a spherical structure and has a pseudo-unitary Galois conjugate; none has a braided Morita representative. The R928 phase refinement leaves four of ten necessary center patterns, all fourteen R941 allocations survive the stated refinements, and R1154 retains its forced semionic data. R1768 has 39 of 40 necessary Gram/indicator branches excluded, while its final cone survives. These necessary data do not construct categories or settle the four remaining questions.

The complete center-domain reduction and exact infeasibility certificates are in `evidence/r3472_exclusion_20261022/README.md`. This accepted decision removes R8_3_3472 from the unresolved ledger. The earlier E21 construction and its research receipts retain their historical scope.

```bash
python3 tools/verify_rank8_exclusion_20261022.py
python3 -O tools/verify_rank8_exclusion_20261022.py
```

Use `--metadata-only` to check source identities and completed replay receipts. Use `--historical` to replay the preceding rank-eight stages in their preserved contexts. That replay explicitly records the reconstructed helper missing from the creative archive and its four revised cache-state diagnostics in a separate checkpoint; it also restores the omitted canonical tensor with its original receipt hash. The current ledger and proof have separate bindings from those historical releases.

</details>
