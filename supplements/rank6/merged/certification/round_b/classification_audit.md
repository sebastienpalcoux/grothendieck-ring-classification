# Rank-six completion audit: classification route and model table

This independent pass inspected the recovered `rank6_work/rank6.tex` (revision
20261203a) and its exact verification programs. It found no additional
substantive mathematical blocker in the portions inspected. This is a focused
audit of the completion route and its numerical closing certificates, not a
verification of every argument in the 612-page manuscript.

## Logical route inspected

The opening classification theorem splits by the degree of the global
Frobenius--Perron dimension field. The stated counts are
`21 + 27 + 4 + 7 + 0 + 2 = 61` in degrees 1 through 6. The sharp global
dimension and multiplicity bounds are consequences of this classification;
they are not used as an a priori census cutoff.

The opening roadmap distinguishes independently proved sphericality,
ineffective finiteness, explicit dimension windows, and arguments beyond those
windows. The proof of the global theorem refers to the corresponding degree
classifications rather than inferring unrestricted completeness from the
multiplicity-nine census.

The following closing portions were read in detail:

- The quartic reductions and completion, approximately lines 31300--31873.
  The remaining conductor-fifteen profile is checked through dimension
  `10^20`, and an explicit first/second/third-moment contradiction treats
  all larger dimensions.
- The sextic completion, approximately lines 31874--32006. The surviving
  conductor pair `(5,7)` is treated above dimension `10^8` by a third-indicator
  bound and incompatible estimates for the normalized dimension sum.
- The diagonal Klein all-height obstruction, approximately lines
  14350--14520. The projective-line compression lemma bounds the relevant
  operator by `2/3`; the resulting inequality conflicts with the Pell
  relation for every `M > 4`.
- The cubic closing corollary and its conductor-nine argument, and the
  quadratic summary theorem, were checked for their stated dependencies.
- The introduction's 61-model table and the interpretation of the census
  counts, non-self-dual count, and two models outside multiplicity nine.

The numerical estimates within the quartic and sextic final proofs have the
correct directions. In particular, the lower bound for a sum of five square
roots is attained at four lower endpoints and the remaining mass. The
normalization by `1-t_0` and the omission of the positive unit contribution
give valid lower bounds. The displayed error allowances cover the rounding
and character-inversion errors used there.

This pass did not independently rederive every modular-representation lemma
used by those proofs, rerun the raw census, or verify the construction of all
61 categorical models. The separate construction audit and the prior
documented checks remain essential parts of the review record.

## Exact programs freshly replayed

All three commands exited successfully with status 0:

1. `python3 rank6_work/code/classification/verify_model_table.py`
   checked 61 pairwise distinct associative based rings, their dualities,
   displayed dimensions, maximum coefficients, and dimension-field degrees.
   It found 24 rings with a non-self-dual simple and degree counts
   `(1,21), (2,27), (3,4), (4,7), (6,2)`.
2. `python3 rank6_work/code/classification/verify_quartic_third.py`
   reproduced all six strict rational separations. In units of 1/10000,
   the lower/upper pairs are `47767/47117`, `48250/47833`,
   `48681/48413`, `49058/48878`, `49379/49269`, and `49745/49644`.
3. `python3 rank6_work/code/classification/verify_sextic_third.py`
   reproduced the dual lower bounds `2856553/15000000` and
   `2405627/30000000`.

An additional independent extraction compared every printed longtable row
with `census/rank6_models.json`. All 61 identifiers, displayed dimensions,
model descriptions, and source-reference strings agree exactly. This matters
because the model-table verifier alone reads the registry rather than the
printed TeX table.

## Small editorial correction recommended

At the proposition labeled `prop:lowerbound` (source line 11722), the link
target is `.../census/rank6_models.json`, but its visible label is
`rank6_models_round12.json`. Both files are supplied, so this is not a missing
data dependency. For precise navigation, change the visible label to
`rank6_models.json` to agree with the actual target and current registry.

No manuscript or repository changes were made by this audit.

## Additional foundational sphericality review

At the integration stage, a second focused reading checked the categorical
foundation of the sphericality reduction. It found no concrete false lemma or
circular dependence in the inspected passages. The following ranges refer to
the recovered revision 20261203a:

- Lines 455--993: all shared preliminaries, including ordinary/signed
  quotients, induction labels, the simultaneous induction object, integral
  Galois columns, trace orders, dimension fields, spherical sections,
  the proper-ratio theorem, and simultaneous Fourier bounds.
- Lines 1000--1073: the universal sphericality theorem and its complete
  degree-by-degree roadmap.
- Lines 1076--1154 and 1449--1465: the initial odd-degree reduction and
  its final treatment of nontrivial gradings.
- Lines 1827--1880: the direct quadratic graded reduction, including its
  use of previously established rank-four results.
- Lines 5939--6028: the quartic proper-subfield ratio argument.

All **193 distinct internal reference targets** in the preliminaries and
sphericality chapters lie within those same two chapters. This was checked
directly from the TeX labels and references. There are therefore no explicit
references from this part of the proof to the downstream 61-ring classification.
The lower-rank external inputs are separate earlier results. This syntactic
check supplements the mathematical reading; it cannot detect every implicit
dependency in all later case calculations.

Specific points checked:

1. On the two quotient blocks, the unit trace is halved; the actual
   sphericalization codegrees are `2 f_V`. The contribution to the quotient
   unit trace is `dim(V)/f_V`, whereas the determinant of central
   multiplication uses multiplicity `dim(V)^2`. Those two different weights
   are used correctly.
2. Ostrik's induction label has categorical dimension `E/f_V`, even when
   the underlying algebra representation is not one-dimensional; its
   induction multiplicity is `dim(V)`. The use of scalar central characters
   in the S-entry formula is consistent with this normalization.
3. If a Galois automorphism fixes `D`, the simultaneous forgotten induction
   object has FP dimension one and contains the unit once, hence is the
   unit. This correctly forces all ordinary and signed formal codegrees
   into `Q(D)`.
4. The equality case of the Perron bound gives a tensor-closed selection
   of one lift of each relevant simple. This proves existence of a spherical
   section without incorrectly requiring all the chosen categorical
   dimensions to be positive. Positivity is invoked separately in the
   proper-ratio equality subcategory.
5. The field/corank lemma uses the simple positive Perron eigenvector on
   each indecomposable component. Equality of signed and ordinary actions
   follows from nonnegative entrywise differences and positive left/right
   vectors. The proof does not presuppose sphericality of the whole category.
6. The proper-ratio theorem obtains its field factorization from the
   simultaneous induction objects. The corank bound applies to the proper
   equality subcategory and is not an application of the final classification.
7. The modular estimates use unitary numerical S,T matrices, a property
   available for arbitrary complex modular categories. They do not assume
   that the original fusion category has a unitary tensor-category structure.

The following primary texts were independently opened and checked:

- ENO, *On fusion categories*, updated arXiv version:
  <https://arxiv.org/pdf/math/0203060>, Theorem 2.3/Remark 2.5,
  Proposition 2.12/Remark 2.13, Remark 3.1, and Theorem 2.30 with the
  following paragraph. These support positivity of squared norms,
  sphericalization, numerical unitarity of modular representations, and
  definition over an algebraic number field.
- Ostrik, *Pivotal fusion categories of rank 3*:
  <https://arxiv.org/pdf/1309.4822>, Theorem 2.13, Corollaries
  2.14--2.15, and Section 5.1. These support the induction normalization,
  dimension-field inclusion, and doubled formal codegrees.
- Gannon--Schopieray:
  <https://arxiv.org/pdf/1912.12260>, Proposition 1.8 and its
  introduction-level explanation of the dimensional grading. This supports
  the ordinary field equality when the universal grading is trivial.
- Nasseh--Sather-Wagstaff--Takahashi--VandeBogert:
  <https://www.math.nagoya-u.ac.jp/~takahashi/gorfib3.pdf>.
  The manuscript's bibliography identifies the correct four-author paper
  used for the Gorenstein fiber-product argument.

This second reading did not repeat the 57-gate sphericality replay or read
all of the later arithmetic casework anew. The existing sphericality audit
records that broader previous coverage.
