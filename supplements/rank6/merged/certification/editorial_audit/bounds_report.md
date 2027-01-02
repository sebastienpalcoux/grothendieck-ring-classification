# Rank-six merger audit: arithmetic bounds and dimension windows

## Scope and outcome

I read the complete assigned range, lines 10335–19305 of `round12/Rank_Six_Fusion_Rings_Round_12.tex`, including the quintic and sextic arguments, odd-exponent results, cubic/quartic finiteness, all quadratic conductor reductions, dimension windows, the trace-576 quartic constructions and center calculations, positivity of the spherical dimension character, the full golden one-pair and two-pair completion, and the concluding numerical corollaries. I revisited the small portions initially truncated by tool output. The subsequent completion material beginning at line19306 belongs to the root agent's audit.

The main mathematical repair in this range is an obsolete discriminant-twelve paragraph whose alleged supporting proposition no longer contains the argument and whose notation is undefined. A later, stronger theorem supplies a short replacement with a noncircular dependency. The other corrections concern incorrect counts, obsolete model status, a precise citation locator, and TeX/prose mistakes.

I found no further counterexample or demonstrable gap in the golden completion after checking its proofs and the targeted exact arithmetic replays listed below. This is a detailed mathematical review and a selected certificate replay, not a formal verification of all inherited code. In particular, I did not rerun the 81,451,541-vector even-sextic scan or every earlier moment separator. Do not describe the audit as independently recomputing every certificate.

The concrete replacements are in `bounds_patches.json`. The helper `build_bounds_patches.py` regenerates that JSON and checks that each original string occurs exactly once in the unchanged Round12 source. Neither the master manuscript nor the repository was edited by this agent.

## What the early theoretical bounds actually prove

The sharp statement

```math
D\le810+360\sqrt5,\qquad \mu\le40
```

is a consequence of the completed rank-six classification and the realization of `C5+40`. The proofs in the early bounds sections do not give this explicit cutoff before the census is classified.

There is nevertheless substantial theory appropriate for an early chapter:

- degree restrictions and the exclusion of degree five;
- conductor inequalities from the modular representation;
- finite lists of possible fields in the relevant cases;
- theoretical finiteness of cubic, quartic, and sextic global degree, using a unit-gcd argument in a fixed number field;
- explicit odd-exponent restrictions and finite dimension windows that are later inputs to the classification.

The unit-gcd argument uses Corvaja–Zannier, Proposition2. Its finite exceptional sets arise from the Subspace Theorem, so this argument does not produce a usable numerical height cutoff. It establishes existence of a bound. Its logic does not need the eventual sharp classification bound.

For sextic finiteness, the positivity of each pair of reciprocal conjugates follows from the elementary rectangular conductor bounds and the norm obstruction. The complete list of41 conductor pairs is useful for later explicit enumeration but is not essential to the abstract finiteness argument. This distinction lets the book present a genuine theoretical finiteness result without implying that an explicit value of the final dimension cutoff was proved there.

A suitable chapter description is **Structural and arithmetic bounds** or **Conductor bounds and finiteness**. Introduce the sharp numerical inequalities only after the completion theorem. Do not describe the census itself, the complete conductor exclusions, or the sharp bound as computer-free. Whether the sphericality reduction is computer-free must be judged from that separate merged proof; this audit does not certify that claim.

### Unit-gcd argument checked

The proof fixes the field after a subsequence, constructs central-induction units and their inverses in the based order, and uses character inversion to obtain a divisibility by `D`. Independent limiting logarithmic vectors exclude each fixed exceptional multiplicative relation in Corvaja–Zannier. In cubic degree, the remaining proportional-codegree case is handled by one distinguishing simple object, whose norm costs at most `8 sqrt(N(D))`; the other factors have subpolynomial norm. This yields the required contradiction to `N(D) >= D`. I found no circular dependence on the classification in this argument.

## Mathematical repair and safe simplification

### Discriminant twelve: removed argument and undefined symbols

The paragraph beginning

> At discriminant12 the `(3,3,b,N)` escape with `N>b` is also ...

contains an argument attributed to `prop:r5-13-new-prefix`. The referenced proposition has since been replaced by a stronger global two-three argument and no longer defines or proves the displayed calculation. The old paragraph uses unexplained `G,A,d_4,e,z_0,y,l,n`. It is not just a stylistic issue: the supplied proof cannot be reconstructed from the cited proposition as currently written.

The replacement in the patch file uses `thm:r5-quadratic-positive` for `D>1650` and then `prop:r5-two-three-global`; the triangle case is already classified by the three invertibles. The dependency is safe:

1. the positivity theorem uses the earlier quadratic window, rational categorical dimension analysis, and the earlier two-pair results;
2. those inputs do not require this discriminant-twelve one-pair paragraph;
3. the global two-three proposition is proved before the discriminant-twelve completion and is independently replayed by `verify_two_three_global.py`.

This replacement removes the obsolete argument while keeping its full mathematical conclusion, including coincident last denominators.

### Reductions that should not be deleted without refactoring

Several late theorems supersede earlier special cases, but their proofs reuse those cases. In particular:

- `thm:r4-exclude-3412` globally excludes the `(3,4,4,12)` profile, but its proof uses earlier conductor-109/145 ingredients. Replacing the earlier proofs with a citation to this theorem would create a cycle unless their shared lemma is first extracted.
- `prop:r5-common-four-universal` treats the common/Gaussian four-row family in every field but incorporates earlier conductor33/28 arguments and the `N=12` result. The shorter final statement does not by itself make those proofs disposable.
- The golden three-pair classification is used forward by some finite-window arguments, but its proof is independent of those windows. I checked that the current cross-reference does not create a mathematical cycle.
- The late positivity theorem is suitable for the discriminant-twelve repair above, but should not indiscriminately replace positivity arguments used to prove its own low-dimensional inputs.

`prop:r5-coset-three` has become unnecessary for the final classification because a stronger earlier universal four-row obstruction excludes its categorical setting. It remains an independent arithmetic statement about potential frames and supports the subsequent explicit `1080+480 sqrt(5)` obstruction. If simplifying further, either present it clearly as an auxiliary frame calculation or first check whether its only downstream use can be removed together with it. I did not delete either statement automatically.

## Counts and completed-status corrections

The quadratic field table explicitly counts realized rings in the completed window. Its golden-field count was9 and its silver-field count was1. They must be10 and2:

- `C5+40` adds the tenth ring over `Q(sqrt(5))`;
- the realized dual-pair ring `R'(4)` gives the second ring over `Q(sqrt(2))`.

The remaining field counts total15, so the corrected table totals27 quadratic rings, agreeing with `Round_12_Classification_Counts.json`.

The corollary on wholly self-dual rank-six rings stated only finiteness, although the completed classification gives an exact count. There are61 rings,24 with a non-self-dual simple, hence37 with all simples self-dual. The already stated degree-at-most-two subcount26 remains correct. The patch gives the exact count and cites the full duality computation, avoiding an unnecessary return to ineffective finiteness in higher degrees.

I updated discovery-era references to57 modeled and two undecided census tensors where the text describes the current result. The original multiplicity-nine census contains59 retained/now realized rings; the additional half-E6 extension gives the60 rings through dimension600. Historical wording that explicitly says “originally modeled” is not inherently wrong and was generally left intact.

After that update, the dimension600 proof's phrase “the third has the same dimension as the second” loses its antecedents. A separate patch identifies the two quartic extensions explicitly.

The exact-three golden one-pair theorem uses the census identifier as an appositive. I put `R6_2_98` in parentheses so its list cannot be read as four distinct rings.

## Primary-source verification

### Corvaja–Zannier

Primary source: https://arxiv.org/pdf/math/0311030

P. Corvaja and U. Zannier, *A lower bound for the height of a rational function at S-unit points*, Monatshefte fuer Mathematik144 (2005),203–224; DOI10.1007/s00605-004-0273-0.

Proposition2, on PDF page7, gives the large-gcd exceptional subgroups `u^p=v^q` with bounded coprime exponents for a fixed error parameter, up to finitely many exceptions. This supports the manuscript's use of independent limiting logarithmic vectors. It does not supply an effective height threshold. The current citation to Proposition2 is correct.

Retrieved browser reference in this agent's source check: `turn569948099view0`. The root agent must open the URL independently before using that reference in a user-facing web citation.

### Fuchs–Runkel–Schweigert parity

Primary source: https://arxiv.org/pdf/math/0110257

J. Fuchs, I. Runkel and C. Schweigert, *A reason for fusion rules to be even*.

The relevant statement is item2 of the paper's unnumbered **Remark**, not “Remark2”. Item2 expressly removes braiding in the palindromic duality situation and permits the reversal permutation with the identity braiding replacement. That is the precise location needed for the nonbraided parity use here. The patch changes the locator to `Remark, item2`; the mathematical use is consistent with that statement.

Retrieved references: `turn881886477view0` and `turn752639799view0`. Again, root should independently open the primary URL before citing in chat.

## Proof coverage notes

| Round12 range | Main material | Audit assessment |
|---|---|---|
|10335–10401|Quintic exclusion|Checked conductor11/25 reduction, dyadic norm obstruction, odd-exponent indicator bound and period-basis conclusion.|
|10402–10665|Sextic finiteness and finite windows|Checked unit-gcd logic, pair estimates, conductor/norm restriction, odd-field classification and interpretation of the even finite scan. The large scan was not rerun.|
|10666–10902|Odd exponent in quadratic, cubic and quartic degree|Read Frobenius and indicator estimates, exact polynomial reductions, tensor reconstruction and the final census comparison.|
|10903–10950|Cubic/quartic finiteness|Checked field equality from induction, unit construction, ideal-gcd inequality and proportional cubic complement exception.|
|10951–11885|Quadratic restrictions, silver family, three pairs, affine lines|Read all modular/rotation/local-order arguments and the affine tensor parametrization. Revisited truncated lines11080–11115.|
|11886–12864|Conductor reductions to the low fields|Read projection, Pell, moment-column and separator arguments. Revisited12040–12095 and12315–12365. Found three missing TeX backslashes and the reference/count corrections.|
|12865–14515|Quadratic window and discriminant12/13/8 completion|Checked the logical order of positivity/window inputs and found the obsolete discriminant-twelve proof paragraph.|
|14516–15935|Quartic small window and trace576 models|Read character reconstruction, indicator obstruction, relative centers, etale-algebra criteria and Morita/condensation results. Updated stale model-status wording.|
|15936–17125|Dimension gaps/windows, rational categorical dimension, positivity|Read exact moment/rotation obstructions and verified positivity dependencies needed for the discriminant-twelve replacement.|
|17126–18168|Golden two-pair and escaped-prefix reductions|Read local2/5 arguments, large-codegree bounds, three-fives obstruction, prefix ledger, Bessel inequality and complete `(4,4,8,N)` exclusion.|
|18169–18914|Golden455/458 endpoints, weighted moments, bounded profiles|Read all proofs, checked numerical/reciprocity calculations and replayed the selected exact scripts below.|
|18915–19305|Three golden pairs and final consequences|Checked independence of the three-pair argument, exact-two-self-dual extraction, final dimension comparisons and the updated self-dual count.|

## Exact replays performed

The replays use the inherited scripts under `round11/classification/`; the Round12 portable package does not duplicate every classification script. This location matters when preparing the merged GitHub code directory.

| Script | Observed successful result |
|---|---|
|`verify_two_three_global.py`|Sixteen saturated joint-Gram patterns and one equal-residue contradiction.|
|`verify_quadratic_unit_orbits.py`|Six empty quadratic height orbits and one nonempty control.|
|`verify_golden_four_five_small.py`|Exactly4,8,4,8,40 short-character pairs in the five displayed shells; all excluded; rational certificate for the `J<166` moment threshold.|
|`verify_golden_458_large.py`|All64 sign choices and the uniform inequalities from `N=3500`.|
|`verify_golden_455_endpoints.py`|All90 short frames; six local exponent classes at `N=16,64,3844`, with the manuscript's least exponents and parities.|
|`verify_golden_458_endpoints.py`|All38 frames through3500 excluded, including two additional periodic-unit tests.|
|`verify_golden_four_bounded.py`|48 arithmetic spectra,260 character frames,20 finite-height dimension records and3 signed records with no surviving tensor;51 unbounded signed frames and33 affine possibilities, exactly as listed.|
|`verify_golden_three_fives.py`|The four short-row shells and both exact two-moment contradictions.|
|`verify_golden_5588.py`|Both frames, indicator signatures and dyadic recurrence congruences.|
|`verify_golden_four_endpoints.py`|All five short-four prefix endpoints and the four final moment inequalities.|
|`verify_golden_prefix_ledger.py`|2597 bounded tuples,25 escaped prefixes, the6500 cutoff at `(4,4,19)`, and26 squareclass possibilities below that cutoff.|
|`verify_golden_bounded_profiles.py`|All2597 bounded profiles and25 coincident endpoints give exactly the seven ordinary frame profiles in the manuscript; the two inherited golden census models are independently recovered.|

The full `verify_golden_bounded_profiles.py` replay completed successfully with exit code0 before handoff. I inspected its exact frame, regular-discriminant and periodic-unit logic; the underlying frame generator works with rational/integer arithmetic and uses necessary, rather than assumed sufficient, conditions. The code's independent model-extraction part reads the inherited two golden census models; the new `C5+40` factorization is separately in the Round12 count file, as the manuscript states.

### Specific exact arithmetic checks in the long golden proof

- The `N=4b^2` reciprocity obstruction in the455 proof has `m_0=(3b^2-5)/2` positive, odd, and3 modulo4. Since `b` is prime to5, `m_0` is a nonzero square modulo5. Therefore the Jacobi symbol `(-5/m_0)=-1`, contradicting the displayed square congruence. The argument also works for composite `m_0`.
- The third-moment inequality reduces to primitive orders dividing180 and the common prime-to30 rational factor in `[-1/6,1]`. `check_third_moment()` replays the exact rational endpoint inequalities.
- The rational squaring certificate for the polarized `J<166` bound was executed successfully; no decimal approximation is used to decide the strict comparison.
- The short-four threshold tests use outward rational square-root enclosures. Their monotonicity directions agree with the written proof.
- In the finite two-pair scan, powers `n=1,...,19` cover `D<10^8`: already `u^20>10^8`, and the denominator mass is less than1. The finite loop is not an unexplained height cutoff.

## Packaging and claim cautions for the merge

1. Retain every proof and result in the singleTeX manuscript; the linked scripts are replay aids for finite exact calculations, not replacements for the written mathematical reductions.
2. Ensure the repository actually contains the inherited `classification/` scripts used above, their imports and census JSON data. Updating links without moving these dependencies would create a broken proof package.
3. Make the exact audit status visible in an internal validation record. Successful selected replays should not be expanded into a claim that every inherited computation was rerun in this merge round.
4. Separate theoretical finiteness, finite explicit windows, and the final sharp classification bound in the introduction and chapter dependencies.
5. The16 exact replacements are mutually compatible when applied to the original text. If the first13 have already been applied, skip already-reflected changes and apply the three new corrections.
