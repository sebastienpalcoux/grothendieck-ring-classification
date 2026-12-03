# Sphericality manuscript: completed mathematical and computational audit

## Outcome

The complete published source was read, from line 1 through line 8959, including every proof, table, finite cutoff, local-order argument and reference list. No material contradiction or unresolved proof dependency was identified in this reading. Two local expository proof repairs are supplied, plus a mandatory correction of the description of computational scope. The complete verification driver was then replayed successfully: **all 57 top-level checks passed, exit status 0**. Its nested full-degree driver verified all 39 complementary degree-six fields, with the remaining two covered by the separate height-200 argument.

This conclusion is narrower than a formal proof verification. The replay establishes that the checked implementations and certificates satisfy their assertions; it does not by itself establish every handwritten reduction that makes the finite enumeration exhaustive. Those reductions were read and checked separately in the audit below.

## Source and reproducibility

- Source: `manuscripts/rank6/sphericality/Sphericality_in_Rank_Six.tex`.
- Length: 8959 lines, 469703 bytes; published PDF: 112 pages.
- SHA-256: `da62cb227822012b2c2b834589a9cfdd22724cf22e55ef2a9cbdf24433b64f83`.
- This source matches the published Hexagon 2611.01078v1 `main.tex`.
- Original arithmetic supplements are frozen by manuscript links at commit `d5750105bb5758f3ad38d2e5464dfcc12c019816`.
- All 82 distinct `codefile`/`codecheck` targets in the manuscript exist in the checked-out supplement. The complete supplement has 93 Python files, 8 C++ files and 28 JSON files. Individual referenced paths, source locations, byte sizes and hashes are in `spherical_inventory.json`.
- Command: `python -u grothendieck-ring-classification/supplements/rank6/sphericality/verify.py --jobs 4 --verbose`.
- Replay log: `spherical_verify_full.log`; complete environment, compiler, per-check timings and log hash: `spherical_verification.json`.
- Verified environment: Python 3.12.16, NumPy 2.3.5, SymPy 1.14.0; portable advertised requirements are Python 3.10+, NumPy, SymPy, and a C++17 compiler supporting 128-bit integers. Python assertions must remain enabled. Replay is offline once these dependencies are installed. The driver copies its inputs to a temporary directory before regenerating intermediates, preserving frozen source certificates.

The driver additionally checks the precise sextic height tree totals: 8,312,559 nodes, 3,200,466 moment leaves, largest leaf upper bound 2097151/2097152. It checks the eight conductor-sixteen interval visit counts against `[13777,3471,2531,2397,2373,2375,2375,2373]`.

## Computer-free scope: required wording

The entire sphericality theorem is **computer-assisted as written**. Its categorical reductions, Galois transport, much of the local-order theory, and the final conductor-eight Morita/Pell contradiction are theoretical. Several other steps explicitly invoke exhaustive exact arithmetic, rational certificates or outward-rounded interval calculations. The finite gates are part of the proof and must remain visible in the merged book, together with their hypotheses, cutoffs and certificate links.

The proposed introduction should say, for example: “We first give categorical reductions toward sphericality, using computer-free arguments. Completing the reduction uses explicitly certified finite arithmetic and interval checks.” It must not describe the completed sphericality theorem itself as computer-free. Obtaining a fully computer-free theorem would require new arguments replacing the gates listed below; no valid general replacement was found in this round.

| Source part | Essential finite work | Representative gate families |
|---|---|---|
| Odd degree | Cubic ratio/height bounds, conductor-seven lattice enumeration, quintic d-number enumeration | `odd_degree_checks/*` |
| Full degree six | Conductor sieve, Fourier/lattice constraints, height bound, rational separating certificates | `sextic_height_bound.cpp`, `sextic_certificates/*`, `sextic_complement/*` |
| Quadratic conductor reduction | Exact conductor and trace bounds, short profile exclusions | `quadratic_conductor_check.py`, `quadratic_trace_bounds.py`, `quadratic_24_28_checks/*` |
| Conductor five | Bounded orbit, two-pair and rational-row checks | `short_orbit_check.py`, `golden_*` |
| Conductor twelve | Recurrences and folded-row enumeration | `twelve_three_twelve.py`, `folded_twelve_check.py` |
| Conductor eight before the final Morita step | Small and large pair enumeration, folded rows and exact inequalities | `folded_silver_check.py`, `silver_*` |
| Quartic field reduction | Field inventory, height bounds, ratio enumeration and rational separators | `generic_quartic/*`, `quartic_more/*`, `quartic_rational_frontier/*` |
| Conductors sixteen and twenty-four | Half-mass trace enumeration, moment intervals and local residue eliminations | `field_checks/half/*`, `field_checks/sixteen/*`, `field_checks/twentyfour/*`, `field_checks/moments/*` |
| Conductor forty | Primitive local order enumerations and square-root counts | `field_checks/forty/*` |

This grouping does not replace the exact 82-path inventory. The individual links must be remapped to the merged repository locations without deleting proof text or moving mathematical arguments to an appendix, companion paper or repository-only document.

## Mathematical review, section by section

### 1. Introduction and main theorem

The proof roadmap agrees with the body: odd and full degree; conductor bounds in degree two; five, twelve and eight; quartic descent; quartic field reduction; sixteen and twenty-four; forty. The original introduction already discloses finite calculations. The merged wording must preserve and sharpen that disclosure. The main sphericality theorem can be stated in the introduction and proved in its own chapter; no downstream classification theorem is required for its proof.

### 2. Two characters of the sphericalization

The ordinary and signed character algebras use the correct multiplicity factors. In particular the trace expression uses representation dimension divided by formal codegree, and does not replace it by the square of that dimension. The lifted codegree is twice the quotient codegree. Central induction labels have the stated dimension and multiplicity; translating by the central sign object changes the signs/twists as required. The field-containment argument uses the fact that a forgotten Galois label of Frobenius–Perron dimension one containing the unit must be the unit itself.

The integral based-order trace pairing and conductor identities were checked, including signed based orders. The Gorenstein fiber-product application has the needed nontrivial fiber product, local dimension-one and perfect-pairing hypotheses. The equality-character subcategory uses equality in the positive Perron bound to force one positive lift for each simple. The proper-subfield dimension-ratio argument and rank/corank Perron-vector argument do not assume the rank-six classification.

One proof sentence about two rational local axes is unnecessarily opaque. `spherical_patches.json` replaces the row-pairing sentence by the direct identity: the coefficient trace of the local identity is `1/g+1/h`, so equal valuations `v` imply divisibility of `g+h` by `p^(2v)`.

### 3. Odd-degree fields

The Galois descent and its cubic exception were checked against the stated reciprocal-mass identities. The cubic and quintic finite reductions retain explicit height/trace bounds, so their searches have a stated mathematical range. The bounds and finite outputs are included in the successful driver replay.

### 4. Full-degree sphericality

The two reciprocal dimension vectors and their common Galois action are used consistently. The conductor sieve reduces to the advertised finite list. The height-200 argument is an outward-rounded interval certificate, not an unproved numerical estimate. The arithmetic conclusion handles the two main fields and the 39 complementary fields separately and exhaustively within the proved reduction.

### 5–6. Quadratic conductor bounds and remaining profiles

The alternating commutator tensor argument correctly forces at least four nonzero triples when a nonzero triple exists, yielding the stated squared-norm contradiction. Nontrivial gradings invoke earlier small-rank results rather than the current rank-six classification. The three-character and rational-complement profiles preserve reciprocal masses and multiplicities. The conductor-twenty-four/twenty-eight reductions and conductor-twelve transition use their indicated local and finite gates.

### 7–8. Conductors five and twelve

The half-mass orbit, three quadratic pairs and rational-intrinsic-dimension alternatives were checked with their separate hypotheses. The conductor-twelve rational rows and folded pairs have distinct supports treated explicitly; the near-group subcategory argument uses the external sphericality result for maximal-rank categories in the correct setting. The recurrence and bounded tables were replayed.

### 9–10. Conductor eight and the Morita/Pell endgame

The finite short and large profiles match the code gate organization. In the split case the four copies of the invertible central object are assigned through the positive fixed lifts; the signs of the negative translates are not silently discarded. The two-rotation formula for the Lagrangian multiplicities agrees with the cited indicator identities. The inherited blocks occupy ten dimensions, leaving two new linear characters. Stabilizer/projective-representation counts force the advertised rank, and the left-action sign twist acts freely on the relevant orbit stabilizers.

The Morita category is spherical because it is built from the positive separable symmetric algebra `1+g` in the original sphericalization, with bimodule dimension equal to underlying dimension divided by two. It does not require a general sphericality theorem in rank twelve. The new codegrees lie in the original quadratic field because their forgotten central labels have dimensions in that field. The source wording could be mistaken for applying the rank-six dimension-field proposition directly to the rank-twelve dual; the second supplied patch makes the actual argument explicit.

The irrational new pair produces the additional Fourier contribution used in the norm contradiction. For rational new codegrees, the free involution, dyadic valuations and reciprocal mass force the stated pair `4,4 beta`; the reduced-numerator congruence is incompatible with the Pell numerator’s prime divisors. This final contradiction is theoretical once the earlier finite profile reduction has been made.

### 11–12. Quartic descent and field reduction

The normalized quartic reciprocal vector has trace one, the d-number ratios are integral, and the odd moment identities use the same reciprocal-mass normalization throughout. The quadratic complement and rational complement cases remain separate until their common bounds have been established. Field lists, exceptional fields and the golden-ratio subcases are tied to specific inventories and separators. No finite search cutoff was found being used without its stated preceding bound.

### 13. Conductors sixteen and twenty-four

The integral bases and discriminants used for the coordinate calculations were checked. The trace-to-one-million search is not used alone as an unbounded proof: the companion moment/interval argument handles the larger range. The conductor-sixteen interval enumeration and conductor-twenty-four modular exclusions both passed in the replay. The common-four-codegree case has the claimed odd moment identities and local restrictions.

### 14. Conductor forty

The indicator argument uses self-duality coming from the totally real ordinary and signed character algebras. The multiplicity-one summands of the symmetric induction algebra have the required symmetric forms. The squared-product congruence is first established on the appropriate basis terms and then extended with the extra factor of two in the mixed terms. The hand proofs for the even dyadic valuation cases and the finite odd-valuation root counts cover different cases; neither should be dropped as redundant. The last valuation case forces rational-coordinate congruence modulo four, contradicting the primitive half-row difference as claimed.

## Bibliography and primary-source checks

There are 24 bibliography entries in the spherical source. Twelve coincide with entries already present in the classification source; twelve are additional. `spherical_bibliography_map.json` supplies all key mappings, and `spherical_bibliography_raw.json` preserves the exact original entries. Reuse the existing EGNO entry if the introduction audit has already added it.

The following delicate external references were checked against primary texts:

- Rank-five Hexagon 2611.00986v2: Lemma 4.1 (unitary modular projection bound), Proposition 4.3 (twist-square bound), Theorem 6.2 (rational signed codegree two exclusion), and Section 8.2 (integral traces force descent). Its v2 author note says only the author name and AI disclosure were added; the relevant theorem numbering is unchanged. It is safe to reuse the existing classification bibliography’s v2 entry.
- Nasseh–Takahashi–VandeBogert, Corollary 2.7 in the authors’ `gorfib3.pdf`: the nontrivial Gorenstein fiber-product criterion used to force a DVR partner and total ramification.
- Dong–Chen–Wang, DOI `10.1016/j.jalgebra.2022.02.020`, Theorem 4.5: sphericality of maximal-rank fusion categories.
- Ng–Schauenburg, arXiv:0806.2493, equation (5.4) and Lemma 2.7: the generalized indicator and rotation/twist identities used in the Morita multiplicity calculation.

Additional primary-text checks completed during the release replay: Bischoff–Jones, arXiv:1909.02816v2, Proposition 2.8 proves pseudo-unitarity is preserved by a graded extension; Schweigert–Woike, arXiv:2204.09018v3, Lemma 7.1 proves symmetry of the canonical Frobenius algebra for a unimodular pivotal finite tensor category; KMRS, DOI `10.1007/s00220-022-04489-5`, equation (2.16) gives the pivotal evaluation/coevaluation structure on the bimodule category. These agree with their uses in the sphericality manuscript.

The audit did not independently reprove every external theorem. Preserve the exact references for the remaining established structural results rather than replace them by an unsupported assertion.

## Merge instructions and internal references

Prefix all 220 source labels by `sph:`. The complete mapping is `spherical_label_map.json`; apply it to definitions and all `ref`, `eqref`, `autoref` or similar internal uses. Source Section 2 is a natural shared-preliminaries chapter. Preserve its mathematical statements and proofs so that the later classification chapter can use them internally.

The classification’s external numbered citations to `pal6` resolve as follows:

| Published citation | Merged internal label |
|---|---|
| Theorem 1.1 | `sph:thm:universal` |
| Lemma 2.1 | `sph:lem:central-witness` |
| Lemma 2.8 | `sph:lem:odd-field-equality` |
| Theorem 3.1 | `sph:thm:odd-degree-descent` |

The combined citation to Lemmas 2.1 and 2.8 becomes references to both internal lemmas. Other unnumbered proof citations to `pal6` become references to the internal sphericality theorem, with grammar adjusted locally. The original spherical paper may remain in the bibliography for provenance, but it is no longer an external proof dependency of the merged manuscript.

## Deliverables

- `spherical_patches.json`: three validated exact-string patches; each old string occurs exactly once in the checked source.
- `spherical_audit_report.md`: this completed report.
- `spherical_inventory.json`: all 82 referenced targets, hashes and source locations; file counts.
- `spherical_verification.json`: successful full replay, environment and all 57 check timings.
- `spherical_verify_full.log`: complete verbose successful output.
- `spherical_label_map.json`: all 220 prefixed labels.
- `spherical_classification_reference_map.json`: exact numbered citation replacements.
- `spherical_bibliography_map.json` and `spherical_bibliography_raw.json`: 24-key merge map and original entries.

No source, master TeX or repository proof file was modified by this audit. The supplied patches are ready for the parent’s controlled assembly.
