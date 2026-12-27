# Provenance and boundaries

<!-- current-frontier -->
**Rank eight · 28 December 2026.** The [Fibonacci and semion model](https://sebastienpalcoux.github.io/grothendieck-ring-classification/constructions.html#Rank8-H40) is No. 103. See the [correction and proof](RANK8_CHANGES.md). The [joint manuscript](../manuscripts/revised/rank8.pdf) by Sébastien Palcoux and Kai Wang classifies all 134 rings. [Table 1](../manuscripts/revised/verification/rank8/models.tex) gives a model for each ring. [Section 748](../manuscripts/revised/rank8.pdf#page=2155) concludes the proof of completeness. **R9_2_137 is the only open case in the released census ranges.** [Current status and proofs](RESEARCH_STATUS.md) · [Open census tensor](../site/dist/downloads/census-open-cases.py)
<!-- /current-frontier -->

Of the 3,527 rank-eight rings of exact multiplicity three, 3,508 have general exclusions and 19 have unitary models. The [rank-six paper](../manuscripts/revised/rank6.pdf) supplies the Morita partner R8_3_941. The [rank-eight paper](../manuscripts/revised/rank8.pdf) supplies the quaternion ring for R8_3_928 (No. 94, formerly A1) and the Hecke dual H₄ for R8_3_1154 (No. 96, formerly No. 95). R8_3_436 retains its independent general exclusion. The [96 basis maps](../manuscripts/revised/catalogues/rank8-atlas.json) compare the constructions with the earlier Atlas profiles. The underlying census is unchanged.

**Rank-seven correction · 13 December 2026.** The [revised §13.5](../manuscripts/rank7/papers/inversion_orbifold_model.tex) excludes `R7_4_35` and `R7_4_2665` by the orders of twists in the Drinfeld center. The 5,805 supplied rank-seven rings of exact multiplicity five have 5,804 general exclusions and one unitary realization, `R7_5_5678` from Rep(AGL(1,7)). These decisions are unchanged.

> **AI-generated research · independent verification pending.** Treat these
> results, proofs, code and data with caution. They have not yet been
> independently verified by human experts or formalized in Lean. Automated
> checks establish only their stated computational scope.

The [fusion-ring-census repository](https://github.com/sebastienpalcoux/fusion-ring-census)
owns the based-ring enumeration and tensors. The original classification import is pinned
to [`2a340871242879665fa7ba2b01fa15b8bdeaada3`](https://github.com/sebastienpalcoux/fusion-ring-census/tree/2a340871242879665fa7ba2b01fa15b8bdeaada3).
Rank-specific source manifests identify the exact census revision used by each
certificate. Classification decisions are separate from census completeness.

## Current scope

| Rank | Census range | General classification |
|---:|---|---|
| 2 | Symbolic, all multiplicities | Two realized rings, both at multiplicity one. |
| 3 | Export through 1,000 | Unrestricted five-ring theorem. |
| 4 | Unrestricted | Exactly 15 models; every categorification is spherical; multiplicity at most 6. |
| 5 | Through 20 (historical census) | Unrestricted: 17 based rings, each with a unitary realization; sphericality and Galois pseudo-unitarity. Sharp bounds μ ≤ 4 and FPdim ≤ 48 + 24√3. |
| 6 | Through 9 (historical census) | Unrestricted: exactly 61 realized based rings and sphericality for every complex rank-six fusion category. The census contains 59 models; two further models have multiplicities 16 and 40. |
| 7 | Through 5 | All 10,006 supplied rings are decided, with 9,978 general exclusions and 28 unitary models. |
| 8 | Through 3 | 4,404 exclusions and 96 unitary models. The paper also gives 38 models beyond multiplicity three. |

The current [rank-five paper](../manuscripts/rank5.pdf) and
[sharp replay](../supplements/rank5/sharp/README.md) use eighteen structural
checks and a 269-ring census, reduced by the sharp dimension bound to
114 rings: 97 exclusions and seventeen models. The multiplicity-twenty
ledger below remains a separate historical computation with 40,999 inputs
and 40,982 exclusions; its hashes and source identities are unchanged.

The [38-case inventory](CASE_INVENTORY.md) now has 31 general exclusions
and seven unitary constructions. The October study left two rank-six cases
open and counted two rank-seven constructions later withdrawn. The merged
rank-six book realizes both previously open rings. The December correction
excludes both rank-seven rings. The dated inventories retain the decisions
recorded at each stage.

The current [rank-six source](../manuscripts/rank6.tex) and
[583-page PDF](../manuscripts/rank6.pdf) combine the full sphericality and
classification arguments. The sharp bounds μ ≤ 40 and
FPdim ≤ 810 + 360√5 are consequences of the classification. The
[accepted successor overlay](../data/rank6_merged_revision.json) records the
three new in-census realizations and binds the canonical manuscript and model
data. The half-E6 extension at multiplicity 16 and C5+40 at multiplicity 40
are outside the original rank-six census; neither receives an invented
multiplicity-nine identifier. The [code and certification package](../supplements/rank6/merged/README.md)
preserves the distinction between fresh release checks and inherited
enumeration or exclusion receipts. Hexagon 2611.01078 remains unchanged.

Across the unchanged 1,434,042-class bounded census, the current accepted
partition is 1,433,508 exclusions, 531 unitary models, one other realized
ring, one pseudo-unitary model with unitarity unproved, and one unresolved
case. Models outside the census include two more at rank six, five at rank seven and 38 at rank eight.

The [revised edition inventory](../data/manuscript_editions/revised-series/receipt.json) binds the new papers and presentation files. The [earlier document manifest](../data/current_document_revision.json) binds
the manuscript sources, PDFs and web copies. The
[earlier classification status](../data/classification_status.json) binds the decision
ledgers and records every exact-multiplicity partition.

## Corrected rank-seven ledger

The [new release](https://sebastienpalcoux.github.io/grothendieck-ring-classification/downloads/rank7-corrected-through-m5.zip)
records 9,978 general exclusions and 28 unitary realizations.
The [manifest](../supplements/rank7/MANIFEST.json) binds the corrected
ledger and the normal and optimized replay receipts. The ledger at
`supplements/rank7/output/rank7_ledger.json` has SHA-256
`f1e53ae84207b9cfcb0e33cd86f2fa241c898d0a03c9278b1235d23ffe3f7a31`.

The [correction](../supplements/rank7/software/twist_order_correction.py)
uses the original 4,201-row ledger through multiplicity four, changes
only the decisions at source lines 82 and 3,980, and leaves the 5,805 new
rows intact. Each basis map is checked against all 343 coefficients. All
10,006 tensors, identifiers and source positions are preserved. The
other 10,004 decisions are identical. The [historical records](../supplements/rank7/data/history_20261020/)
include the two withdrawn catalogue entries with their original positions.
Reinserting these entries recovers the original catalogue hash. Restoring
the original prefix recovers the October ledger hash below. The old
inversion programs test conditional identities. They cannot establish
the required tensor actions.

## Preserved ledger identities

The following hashes identify historical ledgers. Their recorded counts
predate the December rank-six and rank-eight realizations and the rank-seven
correction. The current partitions appear in the scope table above.
Keeping the original bytes permits replay in the original contexts.

| Rank | Ledger SHA-256 | Records | Partition |
|---:|---|---:|---|
| 4 | `969a2a5a84b794a3da1d9cd3978f92324d631760f503f5d208011923a723920f` | 889,530 | 889,515 excluded; 15 realized |
| 5 | `12886636134e0500a403ae1b635f5b901612d64b203dad1e1fdf94b0da2c31f1` | 40,999 | 40,982 excluded; 17 realized |
| 6 | `abb36cb0e7f9196e0a231cb85a601c82a1c8fd398996f77a8961487a7ca692e5` | 25,421 | 25,362 excluded; 57 realized; 2 open |
| 7 | `577d5796f92966900def5aaa934f95a4508461967937c4c6d7f7aaab4826e279` | 10,006 | 9,976 excluded; 30 realized; 0 open |
| 8 | `df7d3c8c89fc6ea610db95e31094bf42e9a076c213b6a550606dd334184a5ced` | 4,500 | 4,404 excluded; 93 realized; 3 open |

The preserved rank-six ledger had 56 unitary models and one spherical model
whose ring has no pseudo-unitary categorification. The current bounded
classification has 58 unitary models and the same non-pseudo-unitary exception.
The rank-four certificate contains
one header and 889,530 decision records. Missing classification coverage is
recorded as `unassessed`, never inferred to be an exclusion.

The rank-five ledger is reconstructed; its [package manifest](../evidence/prepublication_20261017/rank5/package.json)
binds the exact public inputs. Its archive digest is `264fd1b7f1851cbce142ea248a19bc2d0196ba44f350b2f5852e1e77a647a92d`.
The separately retained digest `9261917451d469ece9929a1756f505924cf84adf34e79a0d2e6f68fed43f55cf`
identifies an unavailable source ledger and is not a claim to possess those bytes.

## Archive and source bindings

The rank-six source archive `Rank6_Categorification_M9_Frontier_2026-10-01.zip` has SHA-256
`6f57efc66646f75b5ca307b6cc6660d17972f1453910d92c109b6002ba313cdc` and 780 files.
Its source-bound certificates and replay receipts are identifiable independently
of the current manuscript manifest. The [historical 17 October research download](https://sebastienpalcoux.github.io/grothendieck-ring-classification/downloads/review-update-2026-10-17.zip)
collects the manuscripts and supporting evidence of that release. Current
rank-six files are linked above.

The rank-four compressed certificate is 75,825,461 bytes with SHA-256
`969a2a5a84b794a3da1d9cd3978f92324d631760f503f5d208011923a723920f`;
its [public parts manifest](../supplements/rank4/certificates/manifest.json)
is checked during restoration. The 610-file computational source manifest has
SHA-256 `aea53af376ee1622554e969a3d178b0c42124abd8da3eadc08d62cc5ee5cd851`.
Hashes identify sources and do not certify their mathematics.

## Tensor crosswalks

The [rank-five crosswalk](../data/rank5_crosswalk.json) compares all 28,493
inputs at multiplicities 1–18 under all 24 unit-fixing basis permutations.
The two sets of canonical representatives agree at every multiplicity.
Labels may differ, so certificate transport requires the recorded based-ring
isomorphism. At multiplicities 19–20 the extension verifies 12,506 tensors
in the pinned source order. Its [report](../supplements/rank5/verification/extension19_20_verification.json)
binds tensor source SHA-256 `4542c0871498337ef38ce3903407933289699a5ff06c85ad0f6c2bd57da823fb`.

The [rank-six crosswalk](../data/rank6_crosswalk.json) compares all 25,421 full
tensor lines through multiplicity nine and identical compressed-file hashes.
The import additionally checks all 120 unit-fixing basis permutations and
retains 16,612 established representatives and identifiers.

For the exact scope of full-certificate and continuation checks, see
[verification coverage](PREPUBLICATION_REVIEW.md) and [replay commands](VERIFY.md).
The [AnyonWiki packet](../evidence/anyonwiki/README.md) binds the associators
and tensor identifications used by the positive constructions.

The rank-seven M5 extension is pinned separately to census commit `4e81914a6772ccd5aa2a2b5fe1b6e2cd06e2d700`. Its 5,805 new exact-multiplicity-five tensors and agreement with the earlier 4,201 tensors passed independent computational checks; exhaustive enumeration completeness relies on the supplied producer completion record. The optimized enumeration itself was not independently rerun.

## Historical rank-eight multiplicity-three continuation

The remaining sections record dated proof stages and their replay scopes.
Counts and open-case statements in these historical descriptions refer to
those stages; the current accepted successor is stated at the top of this
page and in [RESEARCH_STATUS.md](RESEARCH_STATUS.md).

The rank-eight multiplicity-three continuation addresses all 3,527 supplied exact-multiplicity-three rings: 3,508 general exclusions, 16 models and 3 unresolved cases. Every recorded model admits a unitary realization. Those three cases were open at that checkpoint. R8_3_941, R8_3_1154 and R8_3_928 have since been realized. R8_3_436 has an independent general exclusion.

The complete census is producer-reported, with independent tensor and isomorphism audits. The supplied optimized source matches both producer run receipts; full enumeration was not independently rerun. The normal and optimized mathematical replay receipts, individually investigated residuals and proof dependencies are in [`evidence/rank8_m3_20261021`](../evidence/rank8_m3_20261021). A candidate has neither a general exclusion nor a constructed associator; it is not an established exotic category. New arguments remain subject to independent human review.

```bash
python3 supplements/rank8/software/verify_m3_continuation.py --output frontier-validation/baseline_normal.json
python3 -O supplements/rank8/software/verify_m3_continuation.py --output frontier-validation/baseline_optimized.json
```

Metadata-only mode checks source identity and reconciliation with both full receipts, without repeating their finite mathematical checks.

## Further rank-eight frontier investigation

The historical frontier stage recorded 25 further general exclusions among the original 34 unresolved M3 cases. The later October construction and research stages left three rank-eight questions. The original M3 ledger, proof inputs and full receipts are unchanged. Their successor October ledger is `evidence/frontier/rank8_ledger.json`; the December constructions realize R8_3_941, R8_3_1154 and R8_3_928.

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

A separately reviewed Galois follow-up reduces the 36 retained R8_3_1154 pair histograms to 25 across the same three center patterns. Its proof and exact replay are in `evidence/rank8_postpublication_20261021/r1154_galois_review/`; the subsequent Hecke construction realizes the ring.

## General exclusion of R8_3_3472

R8_3_3472 admits no fusion categorification over the complex numbers. The sphericalization and Galois reduction covers general complex categories; complete center-frame and twist-orbit domains reduce the remaining case to 628 exact equations in 572 integer variables. A certificate of 1648 rational bound deductions and a final strictly positive separating gap proves infeasibility, with two independent exact checkers. The proof and reproducible certificate are in evidence/r3472_exclusion_20261022/. This complete obstruction supersedes the earlier feasible necessary systems and conditional Morita restrictions for R3472. R8_3_982 remains unitarily realized by the neutral triality component of the exceptional E21 chiral fusion category, with all 512 canonical fusion coefficients identified exactly. At that stage four rank-eight categorification questions remained, namely R8_3_928, R8_3_941, R8_3_1154 and R8_3_1768. Every hypothetical categorification of these four rings admits a spherical structure and has a pseudo-unitary Galois conjugate; none has a braided Morita representative. The R928 phase refinement leaves four of ten necessary center patterns, all fourteen R941 allocations survive the stated refinements, and R1154 retains its forced semionic data. R1768 has 39 of 40 necessary Gram/indicator branches excluded, while its final cone survives. These results were necessary conditions. Later work excluded R8_3_1768 and realized the other three rings.

The complete center-domain reduction and exact infeasibility certificates are in `evidence/r3472_exclusion_20261022/README.md`. This accepted decision removes R8_3_3472 from the unresolved ledger. The earlier E21 construction and its research receipts retain their historical scope.

```bash
python3 tools/verify_rank8_exclusion_20261022.py
python3 -O tools/verify_rank8_exclusion_20261022.py
```

Use `--metadata-only` to check source identities and completed replay receipts. Use `--historical` to replay the preceding rank-eight stages in their preserved contexts. That replay explicitly records the reconstructed helper missing from the creative archive and its four revised cache-state diagnostics in a separate checkpoint; it also restores the omitted canonical tensor with its original receipt hash. The current ledger and proof have separate bindings from those historical releases.

## Rank twelve, multiplicity one · 26 October 2026

The new release classifies 632 supplied rings: 480 general exclusions and 152 models. Of these, 151 are unitary; R12_1_623 has a complex/pseudo-unitary model whose unitarity is unproved. The ten earlier open cases are unchanged. [Current manuscript](../publications/rank12/README.md) · [Complete proof archive and accepted replay](../evidence/rank12_m1_20261026/README.md). Full census enumeration was not independently repeated.
