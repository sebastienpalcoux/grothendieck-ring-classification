# Classification software and evidence

As of 3 December 2026, rank eight at exact multiplicity three has 3,527 supplied rings: 3,508 general exclusions, 17 unitary models and two unresolved cases. The new R8_3_941 realization follows from the Morita construction in the merged rank-six book. R8_3_928 and R8_3_1154 remain unresolved. The existing general exclusions, including R8_3_436 and R8_3_1768, are unchanged.

**Rank-seven correction · 13 December 2026.** The [revised supplement](rank7/README.md) excludes `R7_4_35` and `R7_4_2665` by a twist-order obstruction. The [corrected archive](https://sebastienpalcoux.github.io/grothendieck-ring-classification/downloads/rank7-corrected-through-m5.zip) preserves all 10,006 tensors and the other 10,004 decisions. The 5,805 supplied rank-seven rings of exact multiplicity five have 5,804 general exclusions and one unitary realization, `R7_5_5678` from Rep(AGL(1,7)). These decisions are unchanged.

> **AI-generated research · independent verification pending.** Treat these
> results, proofs, code and data with caution. They have not yet been
> independently verified by human experts or formalized in Lean. Automated
> checks establish only their stated computational scope.

The [merged rank-six supplement](rank6/merged/README.md) supports the complete [61-ring classification](../manuscripts/rank6.pdf), including the entire sphericality proof. The [earlier sphericality supplement](rank6/sphericality/README.md) is preserved for the unchanged published version.

Restore the source datasets with `python3 tools/restore_data.py` from the
repository root. Each rank's guide states its complete inputs, dependencies
and replay scope. A copy of `software/` alone is not a complete verification
package.

| Rank | Entry point | Classification scope |
|---:|---|---|
| 4 | [Current guide](rank4/README.md) · [sphericality replay](rank4/sphericality/README.md) · [earlier replay](rank4/unrestricted/README.md) | Unrestricted classification via spherical descent and the pivotal theorem; local descent leaves zero nonspherical candidates. Earlier finite censuses are preserved. |
| 5 | [Current reading guide](../manuscripts/rank5/README.md) · [sharp-bound replay](rank5/sharp/README.md) · [historical census and replay](rank5/README.md) | Unrestricted: 17 rings; sphericality and Galois pseudo-unitarity. Sharp bounds μ ≤ 4 and FPdim ≤ 48 + 24√3. The earlier census through 20 retains 40,999 inputs, 40,982 exclusions and 17 models. |
| 6 | [Guide](rank6/README.md) · [merged replay](rank6/merged/README.md) · [historical exclusion campaign](../docs/VERIFY.md#complete-rank-six-route) | Unrestricted classification of 61 rings; through multiplicity nine: 25,421 inputs, 25,362 exclusions, 59 models and no open case. Two further models have multiplicities sixteen and forty. |
| 7 | [Guide](rank7/README.md) | All 10,006 supplied rings are decided, with 9,978 general exclusions and 28 unitary models. |
| 8 | [Guide](rank8/README.md) | Through multiplicity 3: 4,404 exclusions, 94 unitary models and 2 unresolved; complete through 2. |

The [38-case inventory](../docs/CASE_INVENTORY.md) now has **31 general exclusions and seven unitary constructions**. The merged rank-six book realized the two previously open cases. The December rank-seven correction reclassified two earlier constructions as exclusions. The dated October evidence retains its original counts for historical replay.

Use the [verification guide](../docs/VERIFY.md) for full base loops and the
continuation chain. Their scopes are separate. The census and enumeration code
remain in [fusion-ring-census](https://github.com/sebastienpalcoux/fusion-ring-census).
Copied census code retains its license and notices. Authoritative classification
ledgers are identified in [provenance](../docs/PROVENANCE.md).

## Generalized Haagerup construction and further restrictions

R8_3_721 is realized by the inherited 1+rho Q-system Morita dual of the C2 de-equivariantization of GH(C8). Exact rank and coefficient bounds, followed by a direct exhaustive fusion completion, identify its entire based ring without assuming census completeness. The earlier center-action analysis leaves three necessary R8_3_1154 patterns. These results are in evidence/rank8_next_20261021/; the later R8_3_65 general exclusion is in evidence/rank8_research_20261022/.

The integrated rank-eight article includes the new construction and restrictions. Categorical arguments, targeted mathematical replay receipts and independent reconstructions are in `evidence/rank8_next_20261021/`. The original frontier ledger, audit and completed replay receipts remain unchanged.

The following commands validate the accepted overlay metadata; they do not repeat the targeted mathematical checks:

```bash
python3 tools/rank8_next.py --check
python3 -O tools/rank8_next.py --check
```

A separately reviewed Galois follow-up reduces the 36 retained R8_3_1154 pair histograms to 25 across the same three center patterns. Its proof and exact replay are in `evidence/rank8_postpublication_20261021/r1154_galois_review/`; the ring remains unresolved.

## Historical R8_3_3472 exclusion stage

R8_3_3472 admits no fusion categorification over the complex numbers. The sphericalization and Galois reduction covers general complex categories; complete center-frame and twist-orbit domains reduce the remaining case to 628 exact equations in 572 integer variables. A certificate of 1648 rational bound deductions and a final strictly positive separating gap proves infeasibility, with two independent exact checkers. The proof and reproducible certificate are in evidence/r3472_exclusion_20261022/. This complete obstruction supersedes the earlier feasible necessary systems and conditional Morita restrictions for R3472. R8_3_982 remains unitarily realized by the neutral triality component of the exceptional E21 chiral fusion category, with all 512 canonical fusion coefficients identified exactly. At that stage four rank-eight general categorification questions remained: R8_3_928, R8_3_941, R8_3_1154 and R8_3_1768. Every hypothetical categorification of these four rings admits a spherical structure and has a pseudo-unitary Galois conjugate; none has a braided Morita representative. The R928 phase refinement leaves four of ten necessary center patterns, all fourteen R941 allocations survive the stated refinements, and R1154 retains its forced semionic data. R1768 has 39 of 40 necessary Gram/indicator branches excluded, while its final cone survives. Those necessary data alone did not construct categories or settle the four questions. The later R8_3_1768 exclusion and December R8_3_941 construction leave R8_3_928 and R8_3_1154 open.

The complete center-domain reduction and exact infeasibility certificates are in `evidence/r3472_exclusion_20261022/README.md`. This accepted decision removes R8_3_3472 from the unresolved ledger. The earlier E21 construction and its research receipts retain their historical scope.

```bash
python3 tools/verify_rank8_exclusion_20261022.py
python3 -O tools/verify_rank8_exclusion_20261022.py
```

Use `--metadata-only` to check source identities and completed replay receipts. Use `--historical` to replay the preceding rank-eight stages in their preserved contexts. That replay explicitly records the reconstructed helper missing from the creative archive and its four revised cache-state diagnostics in a separate checkpoint; it also restores the omitted canonical tensor with its original receipt hash. The current ledger and proof have separate bindings from those historical releases.

