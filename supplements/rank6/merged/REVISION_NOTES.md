# Revision 20261204g

Theorem 1.1 identifies the 61 Grothendieck rings in Table 1.3 up to based-ring isomorphism. Table 1.2 gives their four new categorifications. Of the 59 realized rings in the multiplicity-nine census, 57 already had known models. The dual-pair Klein ring and the quartic Ising extension resolve the census tensors R6_4_155 and R6_8_1660. The half-E₆ extension and the near-group ring C₅+40 have multiplicities 16 and 40.

The book has 583 pages. The [revision letter](../../../manuscripts/hexagon/rank6-revision-letter.pdf) and [focused verification](certification/round_g/README.md) document the changes. The [edition-f evidence](certification/round_f/README.md) supplies the census, model and reconstruction checks.

---

# Revision 20261204f

The revised book has 583 pages and 13 chapters. See the [revision letter](certification/editions/20261204f/Revision_Letter.pdf), [mathematical review](certification/round_f/MATHEMATICAL_REVIEW.md), [census coverage](certification/round_f/coverage.json) and [release replay](certification/round_f/release/SUMMARY.json).

One lemma now treats short signed dimension rows throughout the field analysis. The cubic and quartic projection estimates use the same trace-form identity. A single rank-four subring argument supplies both dimension bounds, and the wider sextic calculation subsumes the earlier six-row exclusion. The model constructions share the pentagon reduction where their hypotheses agree. The chapter review identifies the rank-two through rank-five Hexagon results used in these reductions.

The tensor check compares all 25,421 stored classes up to unit-preserving relabelling and tests 32,945,616 associativity entries. Two independent obstruction tests account for 24,140 exclusions. Historical certificates supply the remaining 1,222, including eleven checked in their frozen multiplicity-nine source context. This covers every recorded exclusion. The generation of the original census was not repeated.

---

# Revision 20261203e

The revised book has 591 pages. See the [revision letter](certification/editions/20261203e/Revision_Letter.pdf), [chapter review](certification/round_e/MATHEMATICAL_REVIEW.md), [full four-prime reconstruction check](certification/round_e/dense_reconstruction.json) and [29-task release replay](certification/round_e/release/SUMMARY.json).

This edition corrects the hypotheses for the half-E6 parameter reduction, consolidates the Q-system estimates, removes repeated conductor and short-row calculations, and uses one slope for fifteen sextic exclusions. An exact census of simple dimensions and proper subcategories verifies the integral-simple and generating-object statements. The classification gives 61 realized Grothendieck rings.

---

# Revision 20261203d

The revised book has 595 pages. The [revision letter](certification/editions/20261203d/Revision_Letter.pdf), [chapter review](certification/round_d/MATHEMATICAL_REVIEW.md), [tensor verifier](certification/round_d/verify_rank_three_and_exponent.py) and [29-task replay](certification/round_d/release/SUMMARY.json) document this round.

The proofs now use one codegree-four argument, one low-dimensional enumeration, a uniform short-row exclusion for several quadratic fields, and one rank-three subcategory count. The chapter review records the corrected integrality, sign, counting and reference details and the independence of the retained arguments. There are 61 realized based rings. The published Hexagon sphericality paper remains at its existing version.

---

# Revision 20261203c

The manuscript has 600 pages and 13 chapters. [Mathematical review by chapter](certification/round_c/MATHEMATICAL_REVIEW.md) · [Exact release replay](certification/round_c/release/SUMMARY.json) · [Complete-registry verification](certification/round_c/verify_consequences.py)

This edition consolidates repeated projection, character, split-prime and indicator estimates. It repairs the quartic mass-estimate hypothesis, removes the later generator classification from two earlier arguments, corrects a spherical indicator citation, and states the separability and noninvertibility hypotheses needed in the Morita arguments. The full-registry subset test replaces several separate generator and subcategory enumerations. All 61 models, their explicit coefficients, and the sharp global bounds are retained. The public results for the bounded census and the higher-rank frontier are unchanged.

The revision letter and the chapter review record the changes, tests, and verification limits. For this working edition Hexagon 2611.01078 remains at the previously published version.

---

# Completion and further review - revision 20261203b

This round completes the interrupted repository integration of the merged rank-six book. The manuscript remains 612 pages in 13 chapters, with one self-contained TeX source. The title, author byline, AI disclosure, all mathematical statements and proofs, all 61 model-table rows and all printed coefficient tables are retained. Hexagon 2611.01078 has not been updated.

## Manuscript correction and independent reading

The displayed filename in Proposition 5.31 now agrees with its actual target, `rank6_models.json`. The revision marker is changed to 20261203b. No additional substantive mathematical correction was found in the portions independently inspected during this round.

The focused reading checks the unrestricted degree-by-degree classification route, the quartic and sextic completion above their finite windows, the diagonal Klein all-height obstruction, and the foundations of the sphericality reduction. All 193 distinct internal reference targets in Chapters 2-3 remain in those two chapters. The proof does not use the final sharp bounds as an unsupported census cutoff. The 61 printed model-table entries agree exactly with the registry.

A separate review checks the C5+40 reconstruction against Izumi's original sufficient conditions, including conjugations and barred indices, the rational 64-dimensional algebra, the full cubic support reduction and the deterministic CRT bound. Its fresh existence replay passes all four stages; the classification recount is checked separately.

## Fresh verification and document checks

- All six model-registry checks pass.
- The complete census correspondence checks all 25,421 rows, seven inherited payload identities and all 59 current census models. The unrestricted registry has 61 models.
- The printed C5+40 certificate and the complete exact existence replay pass. All 64 evaluations at each of the three primes are checked; the CRT bound lifts every residual to characteristic zero.
- The exact quartic and sextic final separation programs pass; the rank-eight Morita bridge's directed interval check also passes.
- The original archive's 674 manifest entries all match. The final TeX has 888 distinct labels, no missing internal reference, no external TeX input and no appendix.
- A fresh three-pass pdfLaTeX build gives 612 pages, no undefined reference or citation, and zero overfull boxes. After normalizing the revision label, only PDF page 189 changes text; only pages 1 and 189 change word placement. Both were visually inspected.

These checks do not re-enumerate the original census, rerun every inherited exclusion or independently rederive every proof in the book. The earlier full sphericality replay and historical exclusion campaigns retain their stated provenance. Complete human verification remains pending.

## Repository integration

The interrupted round had created the computational commit `15beb1bf74e8299faa4e173536c512c715ae1623`, but had not advanced `main` or added the final merged manuscript. This round supplies the canonical manuscript and prepared future-submission archive, updates the current reader and verification guides, and applies an explicit successor overlay to the catalogue. Frozen census inputs, historical ledgers and original receipts remain unchanged.

The current rank-six census counts are 25,362 excluded + 59 realized + 0 unresolved. The multiplicity-sixteen half-E6 extension and C5+40 are displayed as models outside the multiplicity-nine census. The additional rank-eight Morita model R8_3_941 leaves three repository frontier cases: R8_3_928, R8_3_1154 and R9_2_137.

The catalogue recognizes both extra model identifiers and correctly encodes the plus sign in C5+40 links. Current publication metadata takes precedence over older imported rank summaries. Detailed integration checks are recorded in `certification/round_b/`.

An inherited metadata inconsistency was also repaired: the November rank-five byline update had changed its TeX, PDF and source ZIP without refreshing their current file identities. The prior files are preserved in an authenticated predecessor view, and current metadata now binds the actual files; no rank-five content is changed in this round.

The earlier local synchronization report describes the previous prepared checkout. The current completion records and the repository’s `data/manuscript_editions/2026-12-03/status_receipt.json` identify the integrated files and preserve their predecessor hashes. The published Git commit identifies the final branch update.

---

# Merge and correction round 20261203a

## Edition

**Grothendieck rings of complex fusion categories: rank 6** is now a single-source book with 13 chapters. It incorporates the complete classification manuscript and the published rank-six sphericality paper. The title follows the ranks 2–5 Hexagon series. The existing Hexagon record has not been changed.

All mathematical exposition, reconstruction criteria and printed coefficient tables remain in the main manuscript. The historical census paper continues to supply precisely identified references for its pre-existing model constructions; no argument from either merged manuscript has been transferred there.

## Mathematical corrections and clarifications

1. **Sphericality scope.** The categorical reductions are theoretical, but the full proof still uses exact finite and interval checks. The introduction now says computer-assisted. The sphericality theorem is independent of the completed classification.
2. **Bound dependency.** The sharp bounds `D <= 810 + 360*sqrt(5)` and `mu <= 40` are consequences of the complete classification. The theoretical unit-equation finiteness argument remains ineffective in the relevant even-exponent case. The book does not present the sharp bound as an independent census cutoff.
3. **Four-invertible-object argument.** The irreducibility/conductor step is restricted to the proper field-extension case. The equal-field case is handled by the unit argument; the missing distinction had included genuine examples such as Fibonacci times Rep(S3).
4. **Sphericalization and Morita fields.** The field inclusion is routed through the original rank-six category and its sphericalization, avoiding an apparent application of a rank-six assertion to a rank-twelve Morita dual. The local trace divisibility step is also made explicit.
5. **Current counts and completed constructions.** Tables and prose now consistently use 61 global models, 59 models within multiplicity nine, 24 non-self-dual rings and 37 self-dual rings. The rank-three subcategory count is 610 inspected triples in 27 ambient rings. Statements that the Klein, quartic Ising or C5+40 models remain unconstructed have been removed or marked historical.
6. **Construction quantifiers.** The Ising bridge asserts the existence of a suitable unitary realization and algebra. It does not assert that every realization has that algebra. The no-pseudo-unitary exception `R6_2_124` remains explicit.
7. **C5+40 reconstruction.** The bicharacter and operator hypotheses, nonzero Gaussian denominators and conjugation involution in the rational algebra are stated explicitly. The rank-64 algebra is not assumed to be a field. The closing braid/cap claims retain their unitary and branch hypotheses.
8. **Local geometry hypotheses.** The affine witness is explicitly restricted to homogeneous Izumi tensors. The algebraic frame argument uses the bilinear trace pairing, and the real-form antiunitary is identified. Obsolete open-problem prose is removed while preserving the still-open exhaustive classification of relative endpoint choices.

## Simplification and references

- Shared conventions, central-induction lemmas and sphericality references are consolidated. Classification uses internal references to the integrated sphericality proof.
- The explicit Klein, half-E6, Ising/Morita and C5+40 constructions are collected in the final chapter. Structural consequences are collected separately.
- Repeated cubic normalization and selected repeated classification arguments are replaced by internal references to the general results already proved.
- The standard separability step in the Ising and rank-eight constructions uses the exact published criterion of Carpi–Gaudio–Giorgetti–Hillier, while retaining the new algebra construction and the quantitative correction argument.
- The 61-ring introduction table now gives exact proposition, theorem, corollary, table or subsection locations for its model sources. Parent-category constructions are distinguished from the full rank-six tensor identification.
- The historical introduction identifies ENO and EGNO as the main general references, explains Ostrik's rank-two and pivotal rank-three contributions, covers the major rank-six examples including EH1, and places the AI-assisted ranks 2–5 series in that history.
- A separate four-row table identifies the new rank-six realizations and distinguishes new categorifications from previously known candidate fusion rules.

## Reproducibility and repository status

The portable package has `census/`, `code/` and `certification/` directories. Manuscript links lead to versioned GitHub files. The raw census and historical exclusion ledgers remain unchanged; a current overlay records the two new census realizations. All 59 census models are matched by full tensors, not dimension coincidence.

The rank-eight Morita model `R8_3_941` is an additional consequence of the Ising construction. Its exact interval gate passed, so its repository status is also updated. The remaining repository frontier is `R8_3_928`, `R8_3_1154` and `R9_2_137`. These higher-rank cases do not limit the unrestricted rank-six theorem.

The audit found and corrected the issues recorded above and in the detailed reports. Passing the stated finite checks does not justify a claim that every possible mathematical error has been ruled out; further reading rounds and independent human verification remain appropriate.
