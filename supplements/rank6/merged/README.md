# Grothendieck rings of complex fusion categories: rank 6

This is the reproducibility package for the merged rank-six book, revision **20261204g**. The book incorporates the complete sphericality proof and the completed unrestricted classification in a single TeX source. It contains **61 realized based rings** and includes the exact unitary construction of **C5+40**.

[Current PDF](../../../manuscripts/rank6.pdf) · [Single-file TeX](../../../manuscripts/rank6.tex) · [Census](census/README.md) · [Code](code/README.md) · [Certification](certification/README.md)

## Scope

The original multiplicity-nine census has **25,421** based rings. Its current classification has **25,362 exclusions, 59 realized rings and no unresolved cases**. The two formerly unresolved tensors, `R6_4_155` and `R6_8_1660`, now have explicit unitary constructions. The multiplicity-sixteen half-E6 extension and the multiplicity-forty near-group ring are the two further models outside that census.

The sharp global dimension bound is `810 + 360*sqrt(5)`, and the sharp maximum fusion coefficient is `40`. These bounds follow from the unrestricted classification; a bounded census alone does not establish them. The complete sphericality proof is computer-assisted. Its categorical reductions are theoretical, and its finite arithmetic and interval gates are supplied here.

The ring `R6_2_124` admits a spherical categorification and no pseudo-unitary categorification. Thus the statement that all 61 rings have models is not a claim that all 61 have unitary models. A realization never asserts uniqueness of associators.

## Replay

From this directory, install NumPy and SymPy, then run:

```sh
python -m pip install numpy sympy
python code/verify_release.py --output certification/new-core-replay
python code/verify_census_overlay.py --output certification/new-census-check.json
```

The complete sphericality suite additionally needs a C++17 compiler with 128-bit integers. The [code guide](code/README.md) lists the named release suites and their precise scopes. `--suite all` runs all listed release suites, including the 57-check sphericality driver; it is not a fresh enumeration of all raw census inputs or a replay of every historical exclusion program.

## Provenance and manuscript scope

`census/current_realization_overlay.json` records the two new census realizations. The original census, decision ledger and exclusion certificates remain intact; their source and packaged hashes appear in `certification/inherited_source_manifest.json`. The current registry and all 59 census tensor identifications are checked separately.

All mathematical exposition, construction proofs and printed coefficient tables remain in the book. No part of either merged manuscript has been relocated to an appendix, companion paper or GitHub-only proof. The older census manuscript remains a precisely cited source for constructions already established there before the merge.

The published Hexagon sphericality version is retained as a historical source. **This working edition has not been submitted to or updated on Hexagon.**

## Completion and further checking

Revision b completes the interrupted repository integration, corrects one displayed model-registry filename in the manuscript, and records a fresh independent replay of the model registry, full census correspondence, printed C5+40 certificate and complete C5+40 existence checks. A focused mathematical reading checks the classification's high-dimension completion arguments and the foundational sphericality reductions. Its exact coverage and limits are in `certification/round_b/`; the preceding round's evidence remains available.

## Revision c

See the [chapter review](certification/round_c/MATHEMATICAL_REVIEW.md) and [29-task replay](certification/round_c/release/SUMMARY.json). The [full-registry check](certification/round_c/verify_consequences.py) reproduces the generator and subcategory-lattice comparisons.

## Revision d

See the [revision letter](certification/editions/20261203d/Revision_Letter.pdf), [chapter review](certification/round_d/MATHEMATICAL_REVIEW.md), [complete tensor check](certification/round_d/verify_rank_three_and_exponent.py) and [release replay](certification/round_d/release/SUMMARY.json).

## Revision e

See the [revision letter](certification/editions/20261203e/Revision_Letter.pdf), [chapter review](certification/round_e/MATHEMATICAL_REVIEW.md), [simple-dimension and subring check](certification/round_e/verify_incidence.py) and [release replay](certification/round_e/release/SUMMARY.json).

## Revision f

The [revision letter](certification/editions/20261204f/Revision_Letter.pdf), [chapter review](certification/round_f/MATHEMATICAL_REVIEW.md) and [verification guide](certification/round_f/README.md) accompany the 583-page book. The [census coverage report](certification/round_f/coverage.json) accounts for all 25,362 exclusions.

## Revision g

Theorem 1.1 identifies the 61 Grothendieck rings in Table 1.3 up to based-ring isomorphism. Table 1.2 gives their four new categorifications. Of the 59 realized rings in the multiplicity-nine census, 57 already had known models. The dual-pair Klein ring and the quartic Ising extension resolve the census tensors R6_4_155 and R6_8_1660. The half-E₆ extension and the near-group ring C₅+40 have multiplicities 16 and 40.

See the [revision letter](../../../manuscripts/hexagon/rank6-revision-letter.pdf) and [focused verification](certification/round_g/README.md).
