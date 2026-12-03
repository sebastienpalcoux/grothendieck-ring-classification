# Research status and verification scope

**Current classification · 4 December 2026, revision 20261204g.** The merged rank-six book gives 61 realized based rings without an initial pivotality or multiplicity assumption. The three remaining general categorification questions in the repository are R8_3_928, R8_3_1154 and R9_2_137.

> **AI-generated research; independent human verification pending.** Exact checks establish only their stated computational scope.

The project distinguishes proofs, their categorical premises, encoded necessary conditions, and exact computational certificates. Passing a finite relaxation does not establish a category. An exclusion applies to general complex categorification only when its reduction covers arbitrary complex fusion categories.

## Current evidence

The [rank-six manuscript](../manuscripts/rank6.pdf) is a 583-page, 13-chapter
book with a [single self-contained TeX source](../manuscripts/rank6.tex).
Its sphericality proof is independent of the completed classification and uses
exact finite verification alongside categorical arguments. The sharp maximum
fusion coefficient 40 and maximum Frobenius–Perron dimension 810 + 360√5
are consequences of the classification, not independent census cutoffs.

The [verification package](../supplements/rank6/merged/README.md) contains the
61-model registry, the unchanged bounded census, an accepted realization
overlay, construction programs, and source-bound certification records.
Within multiplicity nine the partition is 25,362 exclusions, 59 models and no
unresolved case. The half-E6 extension at multiplicity 16 and C5+40 at
multiplicity 40 lie outside that census. R6_2_124 has no pseudo-unitary
categorification, so the theorem does not claim 61 unitary models.

For C5+40, the finite tensor is reconstructed from printed orbit data. The
verification covers the full Izumi coefficient system, including every cubic
entry through an exact support reduction. Three split primes, all 64 algebra
evaluations at each prime, and an integer coefficient-height bound establish
the identities in characteristic zero. A [separate implementation](../supplements/rank6/merged/certification/round_e/verify_exact_izumi_dense.py) computes all 6,553,600 external cubic entries at each of 256 evaluations over four split primes, including the charge-forbidden entries. Its [certificate](../supplements/rank6/merged/certification/round_e/dense_reconstruction.json) gives the coefficient-height bound and the prime product. Izumi’s reconstruction theorem then supplies the category.

The package distinguishes fresh release replays from inherited census and
exclusion receipts. The release driver's `all` option runs all named release
suites; it does not regenerate the raw census or replay every historical
exclusion. The finite checks do not replace the categorical reductions or
their cited hypotheses. The merged edition has not replaced the published
Hexagon sphericality paper.

## Earlier frontier evidence

The pivotal conjugation lemma and R1768 application received two independent
agent reviews. The six required rational separators were reconstructed and
checked against every allowed column. The recorded 28-check continuation
includes the Anyon Atlas comparison, nine certificates excluding the positive
TY sign for R137, and an independent check of the surviving negative-sign
rational witness. The separate twelve-check predecessor replay retains the
R1768 exclusion and its immutable context. These earlier receipts do not
certify the later rank-six or R8_3_941 constructions.

The earlier general-complex existence gates and categorical completeness of the center domains remain identified mathematical inputs. Their expensive earlier searches were not regenerated in this continuation. No unitarity-only classification is transferred to an arbitrary spherical category.

## Publication checks

The current manifest binds manuscript sources, compiled PDFs, website mirrors
and their exact hashes. Case profiles, band totals, the three-tensor open-case
download and the complete census index must agree with the accepted status
overlay. The bounded fusion-ring census itself is unchanged: 1,434,042 based
rings. A publication-identity check does not assert a fresh enumeration or a
fresh replay of every proof archive.

[Current frontier and proofs](RESEARCH_STATUS.md) · [Replay commands](VERIFY.md) · [Current manifests](../data/current_publication_revision.json) · [Historical checkpoints](README.md)
