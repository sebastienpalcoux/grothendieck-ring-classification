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
