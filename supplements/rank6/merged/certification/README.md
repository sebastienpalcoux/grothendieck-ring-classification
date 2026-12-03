# Certification and the scope of this revision's checks

The merged book contains the mathematical reductions and proofs. This directory records the finite checks replayed during the merge, the exact new-model certificates, and the inherited census evidence. A passing program certifies its stated finite calculation; the surrounding theorem hypotheses and completeness arguments are in the manuscript.

## Checks from the merge round (revision a)

| Check | Recorded result and scope |
|---|---|
| Sphericality | All 57 top-level checks passed, including the nested finite-field, unit, lattice and interval enumerations. |
| Classification segment | All 18 selected cubic, quartic, subcategory and generator checks passed. |
| Final degree-four and degree-six closure | Four additional checks passed: full unit bases, the quartic unit tube through `10^20`, and the quartic and sextic third-moment separations. |
| Additional structural and arithmetic audit | The exact Klein, Ising/rank-eight, all-height and dimension-branch checks recorded in the audit reports passed. |
| Half-E6 construction | Direct characteristic-zero neutral and exterior identities passed; the exterior block sizes are 30, 24, 24 and 46. |
| Current model registry | All six registry/statistical checks passed for 61 rings and the related historical subsets. |
| C5+40 reconstruction | All five stages passed: fresh orbit/tensor regeneration, linear and Gram identities, the complete deterministic CRT verification, and the classification recount. |
| Printed C5+40 certificate | All 136 printed orbit representatives match the exact constructor; the support counts, denominator 480, weighted norm 303/8 and three-prime lifting inequality were independently checked. |
| Full census correspondence | All seven inherited payload identities and all 59 census model tensors matched exactly; the current census has 59 realizations and no unresolved cases. |
| Book assembly | Every labeled source result is retained; equation, proof-environment and explicit-reference checks are recorded in the editorial audit. |

The fresh C5+40 check covers all 6,553,600 cubic index choices: charge conservation makes 5,825,400 identically zero, and 728,200 are evaluated at every required finite-field embedding. The coefficient bound lifts the residuals to characteristic zero. This is a complete deterministic verification, not random testing at selected primes.

`fresh/` contains the copied audit logs and summaries. `c5_40/` retains a separate fresh complete C5+40 run. `geometry/` records the exact sixteen critical-rank operators from the cap-saturation calculation. `census_overlay_verification.json` and `printed_c5_certificate_audit.json` give the two independent release consistency checks.

## Inherited evidence

`inherited/` holds the original decision ledger and four exclusion-certificate collections, compressed without changing their decompressed content. The original rank-six tensor archive and JSON census are in `../census/`. Every packaged and original hash is listed in `inherited_source_manifest.json`, with source commit `7905e073e5b01ba6dbe6d772fe9e8eed349d3746`.

The inherited ledger has 57 original realizations and two formerly unresolved cases. Apply `../census/current_realization_overlay.json` for the current result. Historical status keys and receipts are deliberately retained for reproducibility; they are not the current classification statement.

The merge round did **not** regenerate the raw 25,421-ring census or rerun every historical exclusion. Their completeness and exclusion evidence retain the source-bound provenance described in the original census and the repository's October replay campaign. The new overlay check validates the complete import and all current model correspondences.

## Replay and manifests

See [the code guide](../code/README.md) for exact commands and dependencies. The portable driver writes a complete input hash manifest, individual logs and `SUMMARY.json` to a new directory. It copies its inputs into a temporary workspace and refuses optimized Python.

The release's manifests distinguish code/census identities, fresh-run inputs and the final manuscript identity. They do not turn the complete mathematical argument into a formal proof assistant certificate. Independent human verification remains pending, as disclosed in the manuscript.

## Round b: completion and independent checks

`round_b/` records revision b’s new scoped mathematical readings, fresh registry/census and C5+40 checks, the exact rank-eight bridge replay and the rebuilt document. Its reports state precisely what was inspected and what was inherited. The 20261203a document identities and package manifest are retained under `editions/20261203a/`. The earlier `editorial_audit/status_sync_report.md` records a prepared local checkout whose final integration was interrupted; it is not evidence that the earlier remote branch had already been advanced. Use the current completion records for the integrated edition.

## Round c

See [the chapter-by-chapter review](round_c/MATHEMATICAL_REVIEW.md), [the release replay](round_c/release/SUMMARY.json), [the exact consequence verifier](round_c/verify_consequences.py) and [its output](round_c/consequences.json). The final source was checked against the printed near-group coefficients, the complete model table and the 19 labelled lattice diagrams. Document identities and the portable package manifest for edition b are preserved under `editions/20261203b/`.

## Round d

See the [chapter review](round_d/MATHEMATICAL_REVIEW.md), [release replay](round_d/release/SUMMARY.json), [rank-three and exponent verifier](round_d/verify_rank_three_and_exponent.py) and [output on all 61 tensors](round_d/rank_three_and_exponent.json). The edition-c document identities, audit and manifest are under `editions/20261203c/`.

## Round e

See the [chapter review](round_e/MATHEMATICAL_REVIEW.md), [release replay](round_e/release/SUMMARY.json), [simple-dimension verifier](round_e/verify_incidence.py) and [output on all 61 tensors](round_e/incidence.json). The edition-d document identities, audit and manifest are under `editions/20261203d/`.

## Round f

The [verification guide](round_f/README.md) and [chapter review](round_f/MATHEMATICAL_REVIEW.md) describe the exact checks and their scope. The [census coverage](round_f/coverage.json) combines the new tests with the remaining historical certificates. The [29-task release](round_f/release/SUMMARY.json) and [dense four-prime reconstruction](round_f/dense.json) were repeated. The [edition-e documents](editions/20261203e/) preserve the earlier identities, audit, manifest and revision letter.

## Round g

The [edition-g review](round_g/README.md) and [document checks](round_g/verification.json) cover Theorem 1.1 and Table 1.2. Edition f supplies the [chapter review](round_f/MATHEMATICAL_REVIEW.md), [census coverage](round_f/coverage.json) and [29-task release replay](round_f/release/SUMMARY.json). Its [archived final audit](editions/20261204f/FINAL_DOCUMENT_AUDIT.json) identifies the edition-f documents.
