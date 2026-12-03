# Independent final consistency and dependency audit

## Result

No additional substantive mathematical blocker was identified in this pass. The chapter rearrangement preserves the mathematical content of both inputs. The global 61-ring claim, the historical multiplicity-nine census, and the exceptional non-pseudo-unitary realizations are scoped consistently. Three small editorial fixes are supplied in `merge_final_classification_patches.json`; they apply to the classification source before the assembler's external-reference replacement.

This pass inspected the first compiled merged book and the updated assembler, including the newly registered history/model patches. It did not change the master, assembler, repository, or frozen mathematical inputs. Hashes of the inspected snapshots are recorded in `merge_final_audit_metadata.json`. The root's later layout and history rebuilds should be checked against their own output metadata.

## Mathematical preservation under chapter assembly

The assembler assigns all 39 classification sections and all 14 sphericality sections. The prelude before the first subsection of the old classification section 30 is only two newlines, so splitting its subsections loses no mathematical text. The subsection title sets are disjoint and all assigned exactly once. The Klein construction is moved to the construction chapter with an internal pointer replacing its original position. Shared conventions and the sphericality preliminaries move to the preliminary chapter. All material remains in the main book.

After applying the declared source patches, spherical citation and label remapping, and file-link transformations, all **1,308** mathematical environments from the sources occur unchanged in the merged book:

| Environment | Count |
|---|---:|
| theorem | 227 |
| proof | 631 |
| corollary | 99 |
| lemma | 121 |
| proposition | 187 |
| equation | 30 |
| align | 5 |
| align* | 7 |
| gather* | 1 |

There are no unmatched environments. The detailed result is `merge_environment_preservation.json`.

A separate check covers **1,483** bracketed display formulas. The only source display not matched is the duplicated C5+40 fusion rule in the discarded classification abstract. The same rule remains in the opening classification theorem. This is intentional abstract consolidation, not loss of exposition or a proof. See `merge_display_preservation.json`.

The original section 30 subsections now separated into window, higher-degree, consequence, and construction chapters were independently checked for complete allocation. In particular the full half-E6 coefficient/radicand tables, its exact pentagon proof, the Morita bridge, the higher-degree local-order arguments, and the generator/lattice results remain in the main text.

## Labels, citations, and dependency structure

All 220 labels from the sphericality source acquire the `sph:` prefix. The source-local label/ref/eqref/pageref/autoref transformation is consistent. The inherited classification references to the sphericality paper are converted into the corresponding internal lemmas and theorems. The source and final label/citation checks in the assembler require every reference and cite key to resolve.

The bibliographic coalescing was checked, including the potentially ambiguous `SchopExt -> nearSch`: both keys denote Schopieray's *Categorification of integral group rings extended by one dimension*, JLMS108 (2023), 1617–1641. `SchopNP -> nonpseudo` correctly denotes the separate 2022 paper *Non-pseudounitary fusion*. These two references must not be conflated.

An explicit theorem/lemma/proposition/corollary reference graph, attaching the following proof to its result, has no nontrivial strongly connected components (`merge_dependency_cycles.json`). This rules out cycles formed by the parsed explicit proof references; it is not a substitute for reading implicit mathematical dependencies. The manual check confirms that the sphericality reduction uses lower-rank work and its own local/finite gates, not the new complete rank-six list. The patched rank-twelve Morita passage obtains its field from the original rank-six sphericalization, avoiding a misapplication of a rank-six character-field statement to rank twelve.

The chapter order deliberately contains forward references. They are not cycles. For example the structural bounds chapter uses the separately proved noncommutative and graded classifications, while the later introduction-level sharp maxima are deduced from the complete list. One old occurrence of “preceding noncommutative and graded lists” becomes positionally false after the rearrangement and is replaced by exact theorem references in the supplied patches.

The merged source contains no external TeX `input` or `include`, no external bibliography dependency, and no appendix containing deferred mathematics. The remaining mentions of appendices refer to specific external literature appendices. “Companion” occurrences that remain refer to a polynomial, character row, or verification program, rather than a separate mathematical paper. Relative section/subsection language was inspected: the three remaining “preceding/next section” instances retain their original adjacent mathematical blocks.

## Classification and model-count scope

The following quantities are distinguished consistently:

- **61** total realized based rings.
- **59** realized rings within the historical multiplicity-nine census.
- **57** entries originally modeled in that census, before the two remaining census models were constructed.
- The two additional rings outside that census: the half-E6 extension of maximum coefficient16 and C5+40 of maximum coefficient40.
- **60** rings in the dimension window through600, and **60** rings other than C5+40.

The maximum D=810+360sqrt(5) and maximum coefficient40 are global consequences of the completed classification, both attained by C5+40. Among the other60 rings the extended Haagerup ring gives the dimension maximum and the half-E6 extension gives the maximum coefficient16. The historical smaller windows and provisional profile reductions are retained because they are inputs to the all-height proof. Their remaining conditional wording describes the possibilities at that stage of a proof, and is not automatically obsolete merely because the final theorem later eliminates them.

The revised opening roadmap explicitly distinguishes independent theoretical reductions/finiteness arguments from the final sharp numerical maxima. It does not claim that the entire census is implied by an unproved a priori sharp rank/dimension bound. The sphericality chapter is correctly described as computer-assisted: the categorical reductions are conceptual, but exact finite rational/interval and local-order gates remain in the proof. A global “computer-free” label would be false for the current argument.

One obsolete phrase remains in the quartic Morita-pair statement: “either rank-six candidate.” Both rings are now constructed, so the supplied patch says “either rank-six quartic extension.” Other candidate language found during this search concerns hypothetical arithmetic profiles or possible algebra structures within proofs and remains valid.

## Non-pseudo-unitarity and positive normalization

The introduction correctly singles out R6_2_124, Schopieray's B2(9) adjoint example, as a based ring admitting **no pseudo-unitary categorification**. The classification theorem is spherical; it does not replace sphericality by pseudo-unitarity or unitarity for all 61 based rings.

The later positive-Galois classification has a different quantifier: exactly three based rings admit **some spherical realization** with no pseudo-unitary Galois conjugate. These are R6_2_124, R6_2_40, and R6_2_97. The proof explicitly allows a different realization of the same based ring to have a different intrinsic global dimension. Thus it does not incorrectly assert that the latter two based rings have no pseudo-unitary categorification.

The cubic positive-normalization theorem excludes R6_2_124 explicitly and handles the exceptional finite window before any high-dimensional argument. The quadratic positive theorem is restricted to D>1650. The full positive-Galois threshold theorem is separate and states a sharp bound from the three small exceptional realizations. The high-dimensional cubic/quadratic reductions audited here use these results above their stated thresholds. No use was found that silently applies positive normalization to R6_2_124 itself.

## Independent reading of original classification lines19306–21844

This entire source segment was read independently in this pass, complementing the prior full audit of lines21845–24624. No new substantive defect was identified. The checks concentrated on the following points.

1. **Tensor quotient obstruction.** The norm identity for the two Lagrangian multiplicity vectors, the connected central-algebra support criterion, and the rank-eight exceptional-label argument are compatible. In the last case a proper quotient has dimension below4 but module rank at least4, yielding the stated contradiction.

2. **Second cubic packet.** The normalization of the cubic Fourier modes, the use of first and second indicator moments, and the k=2,3 integral Gram reduction are consistent. For k=3 the row-support parity argument rules out the matrix. For k=2 the negative sign at the extra unit position forces an invertible acting freely, reducing to the earlier free-involution classification.

3. **Vacuum rotation and dyadic Hecke estimate.** The generalized-indicator covariance gives the two translation identities used to annihilate forbidden moments. For characters of orders2,3,4,6 the absolute-square weights are rational because Galois action translates real rows and conjugates the mode at most. In the odd local calculation the primitive character sum gives row orthogonality, with imprimitive levels factoring through the conductor. The two-adic permutation layers give the eigenvalue pairs (1,1),(-1/2,1),(0,-1),(0,0) stated in the text. The joint convex enclosure follows from Cauchy–Schwarz across these layers. This was a mathematical dependency check; the already-passed vertex verifier was not rerun.

4. **Full-degree Morita and local orders.** The Perron multiplicity-one argument gives module rank equal to the field degree. Canonical Lagrangian supports are the vacuum orbit. Trace duality gives the conductor D times the inverse different. The dyadic reductions distinguish the unramified degree-six, split quadratic, and ramified conductor-eight cases; the norm squareclasses are used consistently. The binary radical argument produces three paired simple residues and the claimed unipotent blocks.

5. **Rational cubic complements and codegree three.** The isolated-valuation and inert-prime arguments use independence of multiplicative residue characters and the unramified divisibility needed for the inner-product contradiction. The codegree-three proof distinguishes the rational short row and excludes the remaining modular row patterns. The conductors7,9,13 are then handled by the appropriate already-proved finite or all-height arguments.

6. **Dimension windows.** The cubic unit-packet and quartic polynomial enumerations retain their stated norm, conductor, character, and moment constraints, and their printed exceptional packets and central restrictions remain in the book. The smaller-window results are not removed as “obsolete,” since later conductor arguments cite them.

7. **Half-E6 construction and quartic Morita analysis.** The block sizes, neutral/exterior pentagon equations, orbit-channel signs, full matrix/radicand tables, rank-six/rank-eight module distinctions, and algebra-count arguments were followed through to the Ising bridge. The characteristic-zero half-E6 direct verifier and both bridge modes were already replayed successfully in the earlier audit; no redundant rerun was performed. The previously supplied CGGH replacements for separability and unitary module structures remain in the patched text.

## Remaining fixes supplied

The three exact patches are editorial and do not alter any theorem or proof conclusion:

1. Remove parentheses inadvertently introduced after “by” in an internal sphericality lemma reference.
2. Replace the now-inaccurate positional word “preceding” by exact references to the noncommutative and graded classifications.
3. Replace the obsolete quartic “candidate” terminology in the Morita-pair corollary.

No Hexagon action, GitHub mutation, master edit, or mathematical verifier execution was performed during this final audit pass.
