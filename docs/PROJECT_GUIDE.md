# Project guide

**Rank eight · 28 December 2026.** The [Fibonacci and semion model](https://sebastienpalcoux.github.io/grothendieck-ring-classification/constructions.html#Rank8-H40) is No. 103. See the [correction and proof](RANK8_CHANGES.md). The [joint manuscript](../manuscripts/revised/rank8.pdf) by Sébastien Palcoux and Kai Wang classifies all 134 rings. [Table 1](../manuscripts/revised/verification/rank8/models.tex) gives a model for each ring. [Section 748](../manuscripts/revised/rank8.pdf#page=2155) concludes the proof of completeness. **R9_2_137 is the only open case in the released census ranges.** [Current status and proofs](RESEARCH_STATUS.md) · [Open census tensor](../site/dist/downloads/census-open-cases.py)

> **Primarily AI-generated research. Complete human verification is pending.** Exact checks establish only their stated computational scope.

## Read the project

- [The revised series for ranks 2–8](../manuscripts/revised/README.md) gives unrestricted classifications without an initial pivotality assumption.
- [Local integrality and Brauer theory](../manuscripts/revised/local-integrality-brauer/Local_Integrality_and_Brauer_Theory.pdf) gives the local arguments for ranks two through eight. [Seven subfactors](../manuscripts/revised/rank8-subfactors/Seven_subfactors.pdf) give eight models in rank eight. The [principal and dual principal graphs](https://sebastienpalcoux.github.io/grothendieck-ring-classification/constructions.html#seven-subfactors) are available for all seven inclusions.
- [Rank six](../manuscripts/revised/rank6.pdf), [its companion](../manuscripts/revised/rank6-companion.pdf) and [exact checks](../manuscripts/revised/verification/rank6/README.md) cover the classification and its further properties.
- [Rank five](../manuscripts/revised/rank5.pdf) and the [verification guide](../manuscripts/revised/verification/rank5/README.md) separate the proof by hand from the computational comparisons.
- [Public Atlas](https://sebastienpalcoux.github.io/grothendieck-ring-classification/) presents the current classification and case records.
- [Manuscripts](../manuscripts/README.md) gives one current paper per rank or stated band.
- [Theory and definitions](https://sebastienpalcoux.github.io/grothendieck-ring-classification/theory.html) introduces fusion rings, fusion categories and the structural filters.
- [Current research frontier](RESEARCH_STATUS.md) states exactly what remains open.
- [Verification](VERIFY.md) provides reproducible commands and their limits.

## Rank eight

The [construction table](../manuscripts/revised/verification/rank8/models.tex) contains 99 commutative and 35 noncommutative rings. Of the 134 rings, 116 have a nontrivial proper fusion subcategory. Of the 62 rings with quadratic dimension field, nine are simple and commutative. Nos. 75–77 have odd field norm. Nos. 102, 121–124 and 128 have even field norm. The classification uses no census data. [Table 2](../manuscripts/revised/verification/rank8/pending.tex) lists the thirteen degree-eight fields excluded in the even-norm case. The [conclusion](../manuscripts/revised/rank8.pdf#page=2155) shows that No. 48 is the unique ring with dimension field of degree eight.

The [independent profile comparison](../manuscripts/revised/catalogues/compare_rank8.py) identifies all 96 earlier Atlas profiles with realized rings. R8_3_928 is the quaternion ring, No. 94, and R8_3_1154 is the Hecke dual H₄, No. 96. The unchanged census contains 4,500 inputs through multiplicity three, with 4,404 exclusions. The realized counts at exact multiplicities one, two and three are 48, 29 and 19.

## Rank-seven correction (13 December 2026)

The [bounded rank-seven paper](../manuscripts/rank7/papers/manuscript.pdf)
classifies 10,006 supplied fusion rings through multiplicity five.
The proposed actions in the earlier §13.5 fix the quotient generator.
An independent [twist-order argument](../manuscripts/rank7/papers/inversion_orbifold_model.tex)
excludes `R7_4_35` and `R7_4_2665` without assuming pivotality. The
remaining models at exact multiplicity four are `R7_4_2` and
`R7_4_2019`. In order of increasing multiplicity, the realized counts
are **13, 10, 2, 2, 1**. All 28 have unitary models. The other 9,978
rings have general exclusions. The [supplement](../supplements/rank7/README.md)
separates the current results from the historical calculations.

## Rank-six classification (4 December 2026)

The current book, *Grothendieck rings of complex fusion categories: rank 6*,
combines the sphericality proof and the unrestricted classification in one
self-contained TeX source, with 13 chapters and 583 PDF pages. It proves that
every complex rank-six fusion category admits a spherical structure and that
exactly 61 based rings occur. A [single computation](../supplements/rank6/merged/certification/round_c/verify_consequences.py) determines generators and fusion subcategory lattices directly from the 61 multiplication tables.

The unchanged multiplicity-nine census contains 25,421 rings: 25,362 exclusions,
59 realizations and no unresolved case. Of those 59 rings, 58 have a unitary
model; R6_2_124 has a spherical model and no pseudo-unitary categorification.
Two additional unitary models, the half-E6 extension at multiplicity 16 and
C5+40 at multiplicity 40, lie outside that census. Their inclusion gives the
unrestricted 61-ring list.

The sharp bounds μ ≤ 40 and FPdim ≤ 810 + 360√5 follow from the completed
classification. They are not an independent bound justifying a finite census
cutoff. The full sphericality argument uses exact finite verification as well
as categorical reductions. [Verification scope](PREPUBLICATION_REVIEW.md)
distinguishes those obligations. The published
[Hexagon record 2611.01078](https://hexagonmath.org/2611.01078) is unchanged;
this merged edition remains a working revision.

## Rank-five classification (24 November 2026)

The current series gives unrestricted classifications at ranks 2–5, without
assuming a pivotal structure. At rank five, every complex fusion category
has a pseudo-unitary Galois conjugate and admits a spherical structure.
Exactly seventeen based rings occur, each with a unitary realization; the
sharp bounds are μ ≤ 4 and FPdim ≤ 48 + 24√3.

Start with the [rank-five reading guide](../manuscripts/rank5/README.md),
[canonical paper](../manuscripts/rank5.pdf) and
[exact replay](../supplements/rank5/sharp/README.md).
The [earlier census through multiplicity twenty](../supplements/rank5/README.md)
remains separate historical evidence: 40,999 inputs, 40,982 exclusions and
17 models. Its original counts and records are preserved.

## Two complementary repositories

The [Fusion Ring Census](https://github.com/sebastienpalcoux/fusion-ring-census) enumerates based rings without a categorifiability filter. Its bounded regions contain 1,434,042 rings. This classification repository supplies categorical models and exclusions. The Atlas case directory covers the full census; detailed research profiles are supplied where available. Census-only numerical invariants are never treated as categorical models.

<a id="grothendieck-rings--known-realizations-at-each-exact-multiplicity"></a>

## Decisions and models

An exclusion is recorded at its proved scope: general complex, pivotal, spherical, pseudo-unitary or unitary. A restriction at one level is not automatically an exclusion at a broader level. A realized based ring has at least one categorical model; inequivalent associators are not counted separately. R12_1_623 is recorded as complex/pseudo-unitary with unitarity unproved.

A model must be categorically constructed and matched to the full tensor by an exact based isomorphism. Matching FP dimensions or modular spectra is insufficient. Necessary center matrices, rational witnesses and conditional algebra constructions retain unresolved status.

## Current data

[Current rank-eight data](../manuscripts/revised/catalogues/rank8-atlas.json) · [Earlier all-rank totals](../data/classification_summary_all_ranks.csv) · [Earlier publication manifest](../data/current_publication_revision.json) · [Open census tensor](../site/dist/downloads/census-open-cases.py) · [Current frontier and proofs](RESEARCH_STATUS.md)

The 1,434,042 classes in the bounded census comprise 1,433,508 exclusions,
531 unitary models, one other realized ring, one pseudo-unitary model with
unitarity unproved, and one unresolved case. Models outside the census include two more at rank six, five at rank seven and 38 at rank eight.

## Construction catalogue

“New” refers only to a specific construction that has not, to our knowledge, been explicitly recorded in the literature. The constructions use known methods, with hypotheses and fusion rules checked in the project; this is not a claim of novelty up to tensor equivalence or of exoticness. Independent human verification remains pending. [New constructions](https://sebastienpalcoux.github.io/grothendieck-ring-classification/constructions.html).
