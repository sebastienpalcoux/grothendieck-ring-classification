# Rank eight · Verification files

Sébastien Palcoux and Kai Wang

*GPT-6.3 Astra assisted with the research and preparation of this manuscript. Complete human verification is pending.*

[Manuscript](https://github.com/sebastienpalcoux/grothendieck-ring-classification/blob/main/manuscripts/revised/rank8.pdf) · [LaTeX source](https://github.com/sebastienpalcoux/grothendieck-ring-classification/blob/main/manuscripts/revised/rank8.tex) · [Proof index by ring](PROOFS.md) · [Catalogue](rank8-rings.json) · [Calculation index](checks/index.md) · [Transcript](checks/expected.txt)

The classification gives 134 rings up to based isomorphism. Of these rings, 99 are commutative and 35 are noncommutative. Exactly 116 have a proper nontrivial fusion subcategory. The proof uses no rank-eight census.

Use this directory directly or extract the [reproduction archive](https://github.com/sebastienpalcoux/grothendieck-ring-classification/blob/main/manuscripts/revised/verification/rank8-reproduction.zip). Run the commands below from the directory containing this file. The [model rows](models.tex) and [thirteen octic fields](pending.tex) supply Tables 1 and 2. Each field in Table 2 has an exclusion proof. Both tables are included in the standalone LaTeX source.

## Companion manuscripts

* [Local integrality and Brauer theory for modular categories](https://github.com/sebastienpalcoux/grothendieck-ring-classification/blob/main/manuscripts/revised/local-integrality-brauer/Local_Integrality_and_Brauer_Theory.pdf) gives the local action, decomposition columns, spherical descent and rotation estimates in §§2–6. Theorem 6.18 applies to the ramified scalar three-row in a spherical category. For a category without a given spherical structure, see §§100 and 229 of the rank-eight manuscript. The companion has a separate [computational supplement](https://github.com/sebastienpalcoux/grothendieck-ring-classification/blob/main/manuscripts/revised/local-integrality-brauer/README.md).
* [Local statements and their sources](Local-integrality.md) maps each of the 35 results recalled in rank eight to its source in [Local Integrality v2](https://hexagonmath.org/2612.06459v2).
* [New rank-eight fusion categories from new supertransitive subfactors](https://github.com/sebastienpalcoux/grothendieck-ring-classification/blob/main/manuscripts/revised/rank8-subfactors/Seven_subfactors.pdf) proves the seven constructions in Theorems 3.1, 4.1, 5.1, 6.1 and 7.1. The even parts realize eight rings in four Morita classes. Section 184.1 of the classification identifies the bases, including both orders of multiplication in No. 129. The [graphs and exact calculations](https://github.com/sebastienpalcoux/grothendieck-ring-classification/blob/main/manuscripts/revised/rank8-subfactors/README.md) give the independent construction data.
* For the lower ranks see [rank six](https://github.com/sebastienpalcoux/grothendieck-ring-classification/blob/main/manuscripts/revised/rank6.pdf) and [rank seven](https://github.com/sebastienpalcoux/grothendieck-ring-classification/blob/main/manuscripts/revised/rank7.pdf), except where a historical version is specified.

## Replaying the exact checks

For the seven inclusions run the [construction checks](https://github.com/sebastienpalcoux/grothendieck-ring-classification/blob/main/manuscripts/revised/rank8-subfactors/verification/README.md). The [comparisons](evenparts/README.md) verify the 4,096 ordered coefficients, graph calculations and two reductions of the tube computation for the common rank-26 center. See the [transcript](evenparts/comparisons.txt). The earlier subfactor calculations are still available in the 582-check suite below.

Use Python 3.10 or later with its standard library. Use a C++17 compiler with signed 128-bit integers (`__int128`), invoked as `c++` or selected via `CXX`. It is needed at conductors 40, 48, 60, 80, 105, 120 and 165, for Nos. 94, 103, 127, 131 and 134, and in [checks/quarticgeneratorunits.py](checks/quarticgeneratorunits.py), [checks/quarticsignedunits.py](checks/quarticsignedunits.py) and [checks/quarticinvolutionheight.py](checks/quarticinvolutionheight.py). The last two require GMP with C++ headers and libraries (`gmpxx`, `gmp`). For Nos. 127 and 131 the compiler should support either long double with at least 64 bits of significand or __float128. The Haagerup–Izumi matrix for No. 77, the graph constructions at multiplicities 4, 10, 16, 17 and 27, the checks at ranks 20, 26 and 36 and the primality checks on Fibonacci and Lucas divisors also use PARI/GP (tested with 2.17.3) with gp on PATH. No internet access or external database is needed for the replay.

    python3 -B checks/run.py

The 582 checks can take many hours and use several gigabytes of memory. It keeps intermediate results in memory or in temporary files shared between related calculations. To free the memory used by completed groups before starting the next one, run

    python3 -B checks/replay.py --batch all

This checks the same 582 calculations in 26 successive processes. The last three groups bring together interleaved arguments that share intermediate results. Add `--list` to see the group numbers without running any checks. Replace `all` by a group number to repeat just that group. Each group compares its output with the corresponding transcript lines after the calculations finish.

The checks halt on a failed equality or inequality. The common header [checks/verification.hpp](checks/verification.hpp) rejects C++ builds with disabled assertions and enables container bounds checks with libstdc++. The driver disallows disabled assertions, compares the transcript to [checks/expected.txt](checks/expected.txt) and reports success only if they agree. The expected transcript is used for comparison at the end. It supplies no mathematical inputs. The [index of the 582 calculations](checks/index.md) links each program to the exact lines it produces in the full transcript.

To check just the catalogue and the discriminant-eight trace test, run

    python3 -B checks/replay.py inventory pueight

The [selective driver](checks/replay.py) accepts any of the names in the index. Run `python3 -B checks/replay.py --list` to print them with their transcript lines. Shared preliminary calculations can be substantial even when only one item is selected. The selective driver reports which entries it compares. Section 749, “Guide to the exact calculations,” explains how to audit the checks and where each enters the proofs.

* [checks/exact.py](checks/exact.py) implements the triangular polynomial quotients.
* [checks/seven.py](checks/seven.py) verifies Izumi's equations for C7+7 and C7+14 over the full sets of indices.
* [checks/sixteen.py](checks/sixteen.py) checks the C16 and C4 × C4 near-group inputs over all ordered pairs.
* [checks/five.py](checks/five.py) verifies two inputs on C5. [checks/centers.py](checks/centers.py) determines the remaining triple coefficients of the centralizers in the order-four and order-five cases.
* [checks/pell.py](checks/pell.py) intersects three Pell sequences in each possible field. The height is an explicit parameter of a gap theorem. The program makes no claim beyond that height.
* [checks/gram.py](checks/gram.py) reconstructs the remaining candidate bases using exact arithmetic and verifies the small diagonal inequalities used with the third indicators.
* [checks/cubic.py](checks/cubic.py) implements the cubic unit and trace calculation in the noncommutative case.
* [checks/quartic.py](checks/quartic.py) and [checks/quartic_field.py](checks/quartic_field.py) handle the quartic matrix case with just one invertible simple. The latter adapts the field and lattice routines supplied with the rank-seven paper.
* [checks/integral.py](checks/integral.py) does the common codegree and row calculation for the perfect case and the two transpositions.
* [checks/oneorbit.py](checks/oneorbit.py) recovers the tensors with only the unit invertible and just one irrational pair of codegrees in quadratic degree and odd norm.
* [checks/manyorbits.py](checks/manyorbits.py) uses the two moments and the character traces to treat multiple irrational pairs in the same setting.
* [checks/oddcubic.py](checks/oddcubic.py) bounds the three elementary symmetric functions in the odd cubic case and tests the resulting polynomials.
* [checks/oddsextic.py](checks/oddsextic.py) bounds sextic norms and finds the two cubic lattice orbits.
* [checks/oddquartic.py](checks/oddquartic.py) uses the first and second twist moments to bound every quartic field and reconstruct the four lists of dimensions in odd norm.
* [checks/octic.py](checks/octic.py) bounds the conductors and indices of both character orders in full degree.
* [checks/octic_rays.py](checks/octic_rays.py) uses [checks/octic_units.py](checks/octic_units.py) and [checks/octic_match.py](checks/octic_match.py) for the octic unit lattices and matching of the two orders within the stated height.
* [checks/quintic.py](checks/quintic.py) tests the three small norms in the quintic order with three eights.
* [checks/sextic.py](checks/sextic.py) bounds the even-norm fields of degree six and the ordered sums of reciprocal dimensions.
* [checks/sextic_units.py](checks/sextic_units.py) certifies the supplied positive unit bases by the characteristic polynomials and the index tests.
* [checks/sextic_rays.py](checks/sextic_rays.py) enumerates the sextic units under the height conditions in the paper, including the joint comparison of the signed and ordinary dimension functions.
* [checks/ncimag.py](checks/ncimag.py) tests the two dual pairs in quadratic degree against the matrix and scalar projections.
* [checks/ncfour.py](checks/ncfour.py) uses the scalar order and dyadic transfer at matrix codegree four in quadratic degree.
* [checks/ncstatic.py](checks/ncstatic.py) reconstructs the matrix Gram form and the integral tensor congruence in the three-row case.
* [checks/ncplanes.py](checks/ncplanes.py) computes the remaining real scalar planes of rational codegree in the quadratic matrix case.
* [checks/ncmoving.py](checks/ncmoving.py) checks the signed determinant and the traces for the second moving scalar pair in the quadratic matrix case.
* [checks/psecond.py](checks/psecond.py) repeats the simultaneous Pell test at the second orbit and checks its integral bases and second rotations.
* [checks/twoeight.py](checks/twoeight.py) eliminates difference two in the commutative case with four fixed objects.
* [checks/twozero.py](checks/twozero.py) checks the cubic height and the projected second indicators in the four-fixed-point case.
* [checks/twosign.py](checks/twosign.py) checks the signed and ordinary quadratic spectra with two negative codegrees four.
* [checks/twoforms.py](checks/twoforms.py) cuts off the extra denominator and tests the four compressed forms.
* [checks/twoextra.py](checks/twoextra.py) compares the three remaining positive codegrees and the extra label.
* [checks/tworanges.py](checks/tworanges.py) bounds the two extra codegrees and tests the common vacuum costs.
* [checks/twostatic.py](checks/twostatic.py) completes the four static shared rows by projections and linear congruences.
* [checks/twomove.py](checks/twomove.py) bounds moving shared pairs and solves the final quadratic dimension equations.
* [checks/threecubic.py](checks/threecubic.py) checks cubic discriminants at seven and nine and the three primitive vectors at seven, using a trace-orthonormal basis.
* [checks/threestatic.py](checks/threestatic.py) checks the trace and unit ranges for cubic dimension with a rational complement and two fixed points.
* [checks/trifour.py](checks/trifour.py) checks the positive projection and the quartic dimension and indicator bounds for two fixed simples.
* [checks/trilocal.py](checks/trilocal.py) tests the four-dimensional trace form at two for the unbounded quartic case with two fixed simples.
* [checks/tridescent.py](checks/tridescent.py) compares the two quadratic orders for two fixed points using the positive projection.
* [checks/tritails.py](checks/tritails.py) bounds the three rational supplementary codegrees at two fixed points.
* [checks/triplane.py](checks/triplane.py) recovers the five tables in the shared-four case from the ranges in [checks/tristatic.py](checks/tristatic.py).
* [checks/trimove.py](checks/trimove.py) recovers the positive rows with one missed conjugate pair and a shared negative four.
* [checks/tritwo.py](checks/tritwo.py) uses the invariant from the missed four to recover the remaining small dimensions.
* [checks/tristhree.py](checks/tristhree.py) tests the prescribed mean of the dyadic partners at six.
* [checks/tritwelve.py](checks/tritwelve.py) treats both overlaps sharing twelve and missing six, including the calculation of the two final fields.
* [checks/trizero.py](checks/trizero.py) bounds the three rational codegrees with commuting fixed points.
* [checks/trizstatic.py](checks/trizstatic.py) uses the rational plane and the three relative rows with commuting fixed objects.
* [checks/trizmove.py](checks/trizmove.py) determines the two finite tables and two families with disjoint supports for the moving shared pair.
* [checks/freefour.py](checks/freefour.py) tests the quartic fields and traces at a free involution with positive second indicator.
* [checks/freeminus.py](checks/freeminus.py) tests the projection on the two orbits and recovers the tensor for a repeated pair by the trace calculation.
* [checks/freedescent.py](checks/freedescent.py) compares signed and ordinary dimension rays and tests the signed negative list at a free involution in degree four.
* [checks/freetail.py](checks/freetail.py) uses outward integer intervals for the two small reciprocal positions at the same involution.
* [checks/freefive.py](checks/freefive.py) solves the norm conditions for a Fibonacci vector of denominator three.
* [checks/freeqd.py](checks/freeqd.py) checks the remaining quadratic factors in the descent argument for a free involution. The rational branch at small trace uses the dyadic transfer and spacing argument in §71.
* [checks/freeqa.py](checks/freeqa.py) checks the positive four-row tensors with rational supplementary lengths in quadratic degree, and the second and third moments at five.
* [checks/freeqm.py](checks/freeqm.py) constructs the 500 rational planes at discriminant five with two moving pairs in the free quotient.
* [checks/fibquad.py](checks/fibquad.py) checks the two small signed lengths and the quadratic calculation with a single Fibonacci generator.
* [checks/fiboct.py](checks/fiboct.py) checks the degree-eight conductor test with Fibonacci, two local matrices over the fifth cyclotomic field and the conditional second moment.
* [checks/fibdual.py](checks/fibdual.py) excludes a supplementary nonreal pair over Fibonacci in degree four by interval bounds and an exact norm calculation.
* [checks/fibequal.py](checks/fibequal.py) excludes repeated residual signed lengths in the even-norm quartic Fibonacci case.
* [checks/fibstatic.py](checks/fibstatic.py) bounds two fixed unequal lengths over Fibonacci by integer intervals and completes the enumeration using relative norms.
* [checks/inventory.py](checks/inventory.py) reconstructs the 134 multiplication tables with [checks/model_rules.py](checks/model_rules.py) and verifies the two introductory tables, including exact dimensions from [checks/table_dimensions.py](checks/table_dimensions.py). For No. 77 it calls [checks/inventory.gp](checks/inventory.gp) to verify the Hermitian matrix, the boundary equation and all Haagerup–Izumi identities at order seven.
* [checks/fibmoving.py](checks/fibmoving.py) rules out the positive-conjugate case with two moving pairs over Fibonacci using two simultaneous Fourier estimates and integral Gram matrices.
* [checks/fibcross.py](checks/fibcross.py) verifies the linear combinations in [checks/fibcross.json](checks/fibcross.json) for the two signed quotients at opposite places.
* [checks/fibheight.py](checks/fibheight.py) bounds the smaller dimension ratio by testing the residual Gram matrices.
* [checks/fibunits.py](checks/fibunits.py) reconstructs the two quartic signed orbits over Fibonacci and tests the Perron quotients in all thirteen fields.
* [checks/freestatic.py](checks/freestatic.py) checks the conductor and Pell inequalities for the four equal negative codegrees.
* [checks/paulires.py](checks/paulires.py) compares the three Pell sequences modulo ten primes in the remaining eight fields.
* [checks/golden.py](checks/golden.py) checks the four irrational pairs, the congruence classes and the complementary frames.
* [checks/lowmass.py](checks/lowmass.py) bounds the reciprocal trace for four moving pairs before spherical descent.
* [checks/fourblocks.py](checks/fourblocks.py) computes the two integral columns at formal codegree four and tests the last rational possibilities in the positive center.
* [checks/threecolumn.py](checks/threecolumn.py) checks the split three-column using the two moments and norm and trace divisibility.
* [checks/threefixed.py](checks/threefixed.py) tests the three bounded positions for a positive quadratic realization.
* [checks/highpu.py](checks/highpu.py) tests limits for quadratic discriminants at least thirteen.
* [checks/twelvebound.py](checks/twelvebound.py) tests the supplementary positions at discriminant twelve in the spherical problem.
* [checks/signedfour.py](checks/signedfour.py) checks the indicator possibilities at fixed signed pairs in the fields of discriminants 8 and 12.
* [checks/signedfive.py](checks/signedfive.py) checks four moving signed pairs over the golden field.
* [checks/signedtwelve.py](checks/signedtwelve.py) checks the two rational signed codegrees at discriminant twelve with three unbounded pairs.
* [checks/goldgap.py](checks/goldgap.py) tests the fixed signed pair at discriminant five using the two projection bounds and Parseval.
* [checks/silvergap.py](checks/silvergap.py) checks the fixed signed pair at discriminant eight and the weighted bounds at larger indices.
* [checks/silverfour.py](checks/silverfour.py) minimizes the projection estimates for the signed four with positive evaluation.
* [checks/silverblocks.py](checks/silverblocks.py) tests the signed static list and the two ordinary four-columns at discriminant eight.
* [checks/silverstatic.py](checks/silverstatic.py) bounds the fixed codegree lists at discriminant eight with two unbounded rational codegrees.
* [checks/silvermoving.py](checks/silvermoving.py) tests the fixed moving pair and the lists without a four at discriminant eight.
* [checks/silvercolumns.py](checks/silvercolumns.py) bounds the static codegrees and tests the rational four with two growing pairs.
* [checks/silverpower.py](checks/silverpower.py) combines the rational columns at powers of two by their trace congruences and Gram matrices.
* [checks/goldtails.py](checks/goldtails.py) tests the four fixed rational codegrees in the golden field when both other rational codegrees grow.
* [checks/goldfixed.py](checks/goldfixed.py) tests the fixed irrational pairs in the golden field when two rational codegrees grow.
* [checks/goldmoving.py](checks/goldmoving.py) checks the bounds and lists with three irrational pairs over the field of discriminant five.
* [checks/goldstatic.py](checks/goldstatic.py) bounds and tests the four fixed rational codegrees at discriminant five.
* [checks/goldcolumns.py](checks/goldcolumns.py) tests their dyadic blocks and the columns of all small powers of two.
* [checks/cubichigh.py](checks/cubichigh.py) checks the large cubic conductors with five rational supplementary codegrees.
* [checks/cubicsmall.py](checks/cubicsmall.py) bounds the cubic height and reconstructs two simple candidate rings by a ternary trace form.
* [checks/cubicsigns.py](checks/cubicsigns.py) checks signed multiplication and second indicators on both cubic tables.
* [checks/cubiccenter.py](checks/cubiccenter.py) recovers dimensions, twists and forgotten images for the positive center of No. 133.
* [checks/cubicdata.py](checks/cubicdata.py) determines the modular matrix and verifies its identities and Verlinde coefficients in the seventh cyclotomic field.
* [checks/cubictails.py](checks/cubictails.py) bounds two cubic orbits using the second indicator and local logarithms.
* [checks/cubicdouble.py](checks/cubicdouble.py) enumerates and tests the five remaining positive double cubic spectra. For the fifth it verifies the dyadic match and the short parity argument for both Frobenius generators.
* [checks/cubicintrinsic.py](checks/cubicintrinsic.py) tests rational intrinsic dimensions and the trace bound at conductor 31.
* [checks/cubicdescent.py](checks/cubicdescent.py) tests the two effective ranges for signed cubic descent and compares lift lengths.
* [checks/cubiclarge.py](checks/cubiclarge.py) applies the scalar indicator tests to the two large signed cubic orbits.
* [checks/cubiccolumns.py](checks/cubiccolumns.py) tests the signed columns, block sums and trace congruences at conductor seven.
* [checks/cubicordinary.py](checks/cubicordinary.py) compares the ordinary and signed tables with five rational ordinary codegrees. It uses the moment tests in [checks/cubicmixed.py](checks/cubicmixed.py).
* [checks/cubicend.py](checks/cubicend.py) tests the two ordinary cubic orbits in the absence of a positive conjugate.
* [checks/octthird.py](checks/octthird.py) bounds the third rotation and the second smallest reciprocal in each octic field still under consideration.
* [checks/sixirr.py](checks/sixirr.py) checks the supplementary quadratic pairs at even discriminant in degree six.
* [checks/sixrat.py](checks/sixrat.py) tests the unequal integer codegrees in the signed sextic case.
* [checks/sixpositive.py](checks/sixpositive.py) tests the two supplementary columns for twenty positive sextic conductor pairs.
* [checks/sixsmall.py](checks/sixsmall.py) uses the smaller codegree bound at the conductor pairs (5,13) and (8,7).
* [checks/sixlogs.py](checks/sixlogs.py) separates a local projection equality from the large-dimension range by an integer lattice calculation.
* [checks/six59.py](checks/six59.py) checks the rational supplementary columns at conductors five and nine.
* [checks/sixmode.py](checks/sixmode.py) checks the quadratic estimate and the irrational pairs at conductors five and nine.
* [checks/six21.py](checks/six21.py) checks the quadratic and equal codegrees at conductors twenty-one and seven.
* [checks/sixthirdfree.py](checks/sixthirdfree.py) checks the last three irrational rows at conductor thirteen.
* [checks/sixdygrid.py](checks/sixdygrid.py) checks the two dyadic columns at a common sixteen.
* [checks/sixjoint.py](checks/sixjoint.py) checks the linked local Weyl entries and the last five sextic parameter sets.
* [checks/octenergy.py](checks/octenergy.py) compares the norm of the second indicator on seven positions with the lower bounds from the third indicator.
* [checks/b27.py](checks/b27.py) calls [b27.gp](checks/b27.gp) to construct the rank-eight ring of multiplicity 27 from the graph. It verifies duality, unitarity, all cyclic decompositions and the entire even tensor.
* [checks/qdata.py](checks/qdata.py) verifies the rank-twenty modular matrices and [A1-centralizer.json](A1-centralizer.json) using [qdata.gp](checks/qdata.gp).
* [checks/qmodules.py](checks/qmodules.py) computes the possible actions on four pairs for A2 and A3.
* [checks/rotdata.py](checks/rotdata.py) recovers the common rank-36 modular data with [rotdata.gp](checks/rotdata.gp) and checks both restriction matrices.
* [checks/sphgold.py](checks/sphgold.py) checks the two ranges of intrinsic dimension in the spherical descent theorem for simple commutative quadratic rings.
* [checks/pueight.py](checks/pueight.py) checks the three moving pairs at discriminant eight, using the dimension plane and local tests on all 72 lists. It also checks the relative trace from the real quartic field and the cube obstruction independently.
* [checks/pularge.py](checks/pularge.py) checks the explicit bound on two rational codegrees over the golden field.
* [checks/pumoving.py](checks/pumoving.py) bounds both supplementary pairs over the golden field when exactly two codegrees are rational. Its five_cutoff function tests the unit coefficient on the 95 tuples of Lemma 192.2.
* [checks/pufinal.py](checks/pufinal.py) excludes three moving pairs over the golden field in the spherical problem.
* [checks/puseparated.py](checks/puseparated.py) excludes separated Perron residues at two fours, using the general quadratic dimension lists from [checks/puquadratic.py](checks/puquadratic.py).
* [checks/pucommon.py](checks/pucommon.py) excludes two formal codegrees four with coincident Perron residues in the simple spherical quadratic problem.
* [checks/puhigh.py](checks/puhigh.py) treats four static positions and bounds a symbolic sixth at quadratic field discriminant at least 40, using [checks/pustatic.py](checks/pustatic.py) for the character lattices.
* [checks/pufinite.py](checks/pufinite.py) reconstructs the bounded dimension planes and applies the short character and second indicator tests at discriminant at least 40.
* [checks/pumidmove.py](checks/pumidmove.py) bounds the supplementary pair and tests the remaining spectra with four static lengths at discriminants 13 through 37.
* [checks/pumidsymbol.py](checks/pumidsymbol.py) bounds the last two lengths at discriminants 13 through 37. Its final step uses [checks/pumidproduct.py](checks/pumidproduct.py) for the common divisors of the dimensions.
* [checks/pumidfinite.py](checks/pumidfinite.py) handles the bounded lengths with [checks/pumidrows.py](checks/pumidrows.py). The four tables over the field of discriminant thirteen are reconstructed by [checks/thirteenrows.py](checks/thirteenrows.py).
* [checks/thirteendata.py](checks/thirteendata.py) checks the two modular data of rank 26, the restrictions for Q2 and Q4, and that for Q17 in the realized common center.
* [checks/q4.py](checks/q4.py) checks the index 4+sqrt(13) construction by exact path bases on the sixteen positions. It computes the block at a primitive third root with [checks/q4tube.gp](checks/q4tube.gp). It then runs [checks/q2.gp](checks/q2.gp) on the opposite sector, verifies the coproduct and the commutator, then runs [checks/q17.gp](checks/q17.gp) to solve the second coalgebra problem by exact linear systems on the symmetric square and on the minors. The first multiplication matrix has four distinct eigenvalues. It checks both bimodule Gram matrices and the free module calculation for Q17. Use `python3 -B checks/q4.py --alternatives` for the two other choices of reduction and the reversed order of the arrows. These additional comparisons are optional.
* [checks/pudozen.py](checks/pudozen.py) tests the four rational codegrees and corresponding character frames at discriminant twelve.
* [checks/pudozenstatic.py](checks/pudozenstatic.py) bounds the last lengths at discriminant twelve and tests the trace rows of the six rational codegrees using a single symmetric matrix of fusion coefficients.
* [checks/pusilverstatic.py](checks/pusilverstatic.py) tests the six rational codegrees at discriminant eight with the two exterior labels and the product bound.
* [checks/pusilverlong.py](checks/pusilverlong.py) bounds the fourth static length at discriminant eight by two column tests and a product argument.
* [checks/pusilverbound.py](checks/pusilverbound.py) bounds the second irrational pair at discriminant eight using the local Weyl coefficient at two. The equality test separates the indicator evaluations at repeated lengths.
* [checks/pusilverend.py](checks/pusilverend.py) recovers the five character tables at discriminant eight and tests the second indicators.
* [checks/silverpair.py](checks/silverpair.py) checks both even categories at index 4+sqrt(2) with [silverpair.gp](checks/silverpair.gp), using two primes for basis selection.
* [checks/silverthird.py](checks/silverthird.py) checks two coalgebras in the second category using [silverthird.gp](checks/silverthird.gp) and finds the possible module and bimodule dimensions.
* [checks/silverfourth.py](checks/silverfourth.py) constructs S4 and checks unitarity, duality and closure with [silverfourth.gp](checks/silverfourth.gp) over the field generated by sqrt(2), sqrt(7) and i.
* [checks/goldenprefix.py](checks/goldenprefix.py) bounds the fifth length over the golden field with six static positions, using two Fibonacci to Lucas ratios.
* [checks/goldenlast.py](checks/goldenlast.py) bounds the sixth rational codegree over the golden field using integral images of the five other static rows.
* [checks/goldenfinite.py](checks/goldenfinite.py) tests the bounded six rational formal codegrees over the golden field through character inversion.
* [checks/goldenhead.py](checks/goldenhead.py) bounds the third fixed length and the supplementary moving pair in the presence of a large fourth length.
* [checks/goldenframes.py](checks/goldenframes.py) tests three rational lengths and the supplementary pair at discriminant five when the last length is at least one million.
* [checks/goldenproduct.py](checks/goldenproduct.py) bounds the remaining coordinate by products and a norm congruence, verifies the trial primes with GP and tests the divisors of the Fibonacci and Lucas numbers.
* [checks/goldenwindow.py](checks/goldenwindow.py) computes the common list of four lengths at discriminant five when both irrational pairs are large.
* [checks/goldenfivebound.py](checks/goldenfivebound.py) tests the primitive divisor restrictions and the two Fibonacci ratios for the lists with a five.
* [checks/goldenplain.py](checks/goldenplain.py) uses the finite column relations and checks the final projections with no five.
* [checks/goldenranges.py](checks/goldenranges.py) uses the prefix estimates at the two thresholds for the finite calculation.
* [checks/goldenspectrum.py](checks/goldenspectrum.py) verifies the factors of the Fibonacci and Lucas numbers with GP and recovers the possible four-length spectra.
* [checks/goldenend.py](checks/goldenend.py) assembles the two planes and tests the products at discriminant five.
* [checks/threeexact.py](checks/threeexact.py) solves the split and ramified ranges at three in both orders.
* [checks/signedhigh.py](checks/signedhigh.py) tests the two supplementary signed pairs in higher discriminant via the six-row and two moment divisibilities.
* [checks/signedone.py](checks/signedone.py) eliminates the last signed pair outside discriminants 5, 8 and 12 by reciprocal masses, divisibility and indicators.
* [checks/signed12four.py](checks/signed12four.py) excludes four signed pairs at discriminant twelve using the helper [signedsmall.py](checks/signedsmall.py).
* [checks/signed12one.py](checks/signed12one.py) uses [signed12join.py](checks/signed12join.py) and [signed12frame.py](checks/signed12frame.py) for the one supplementary signed pair at discriminant twelve.
* [checks/signed12tiny.py](checks/signed12tiny.py) bounds the mass of the signed dimension pair at twelve with two supplementary pairs.
* [checks/signed12middle.py](checks/signed12middle.py) improves the lower bound at twelve by combining two indicator estimates with the scale congruences.
* [checks/signed12direct.py](checks/signed12direct.py) lists the signed spectra at twelve up to the proved scale bound.
* [checks/signed12short.py](checks/signed12short.py) excludes larger scales with a short supplementary pair at twelve.
* [checks/signed12long.py](checks/signed12long.py) excludes larger scales with two long supplementary pairs at twelve.
* [checks/signed12end.py](checks/signed12end.py) uses dyadic blocks and conductor exponents to finish discriminant twelve.
* [checks/silverfourlow.py](checks/silverfourlow.py) bounds small signed dimension masses at eight with three supplementary pairs using [silverdata.py](checks/silverdata.py).
* [checks/silverfourmid.py](checks/silverfourmid.py) checks the remaining interval of small masses with four signed pairs at eight.
* [checks/silverfourlarge.py](checks/silverfourlarge.py) bounds the signed dimension multiplier for four pairs at discriminant eight.
* [checks/silverfourend.py](checks/silverfourend.py) compares both orders at discriminant eight, allowing repeated pairs and using the full ordinary energy in both indicator bounds.
* [checks/silveronelow.py](checks/silveronelow.py) checks the small static lengths, primitive parts and final dyadic estimates in the one-pair mass bound at eight.
* [checks/silveronelong.py](checks/silveronelong.py) bounds a static codegree with nonrational evaluation in the signed order at eight.
* [checks/silverone.py](checks/silverone.py) uses the integral classes in [silveronejoin.py](checks/silveronejoin.py) to obtain the seventeen spectra in the local obstruction at eight. It also checks the indicators and reconstructs the remaining rows with [silveroneframe.py](checks/silveroneframe.py).
* [checks/silvertwotiny.py](checks/silvertwotiny.py) excludes the small mass range with two supplementary signed pairs at eight.
* [checks/silvertwoend.py](checks/silvertwoend.py) verifies the sixteen signed lists through multiplier 100000 at discriminant eight. It uses [silvertwodirect.py](checks/silvertwodirect.py), [silvertwojoin.py](checks/silvertwojoin.py) and [silvertwoxz.py](checks/silvertwoxz.py). The additional tests on moving indicators follow the local argument.
* [checks/silvertwolarge.py](checks/silvertwolarge.py) bounds one of the two supplementary pairs when t is at most 1/2000.
* [checks/silvertwomid.py](checks/silvertwomid.py) excludes small reciprocal mass with a short supplementary pair at eight.
* [checks/silvertwoordinary.py](checks/silvertwoordinary.py) checks the ordinary dimensions when there is one dyadic block and small ordinary energy at eight.
* [checks/silvertwoequal.py](checks/silvertwoequal.py) treats equal norm between a supplementary signed pair and the dimension pair at eight.
* [checks/silvertwoweight.py](checks/silvertwoweight.py) bounds the repeated length and both supplementary masses at eight.
* [checks/silvertwoshort.py](checks/silvertwoshort.py) bounds the smaller supplementary multiplier at eight.
* [checks/silvertwopos.py](checks/silvertwopos.py) checks the extra axis, dyadic blocks and ordinary completion at a positive signed four.
* [checks/silvertworepeat.py](checks/silvertworepeat.py) groups a repeated pair with identical Perron evaluations and tests the resulting congruence at eight.
* [checks/silvertwoprice.py](checks/silvertwoprice.py) checks the two ordinary columns, low energy lists and prescribed scales at eight.
* [checks/silvertwostatic.py](checks/silvertwostatic.py) calculates the remaining static signed rows at eight by the positive-four and energy results.
* [checks/silvertwoodd.py](checks/silvertwoodd.py) checks the odd and small dyadic cases at eight by the two columns and primitive divisors.
* [checks/silvertwomass.py](checks/silvertwomass.py) eliminates the remaining ordinary triples at discriminant eight.
* [checks/silvertwogcd.py](checks/silvertwogcd.py) checks the simultaneous ordinary and signed moment congruences at eight.
* [checks/silvertwoeights.py](checks/silvertwoeights.py) checks the ordinary triples and small indices with one ordinary four.
* [checks/goldsignlow.py](checks/goldsignlow.py) bounds the signed dimension mass with four static positions at five.
* [checks/goldsignone.py](checks/goldsignone.py) matches the two orders at five and checks the final norm congruence.
* [checks/goldsignfour.py](checks/goldsignfour.py) uses the dyadic partner and indicator bounds for three supplementary signed pairs at five.
* [checks/goldsignfourend.py](checks/goldsignfourend.py) completes the four-pair calculation in discriminant five.
* [checks/goldsigntiny.py](checks/goldsigntiny.py) bounds the dimension mass with two supplementary signed pairs over the golden field.
* [checks/goldsignequal.py](checks/goldsignequal.py) excludes a supplementary pair with norm equal to that of the signed dimension at large scale.
* [checks/goldsignsmall.py](checks/goldsignsmall.py) compares both orders through signed multiplier 100000 for two supplementary pairs at five.
* [checks/ade.py](checks/ade.py) recovers every pointed matching graph from its underlying algebra object in the four ADE models.
* [checks/goldsignmid.py](checks/goldsignmid.py) improves the lower bound on the signed dimension mass for two supplementary pairs at five.
* [checks/goldsignlarge.py](checks/goldsignlarge.py) completes the last two divisor calculations at discriminant five.
* [checks/quarticdouble.py](checks/quarticdouble.py) compares two quartic character orbits in a spherical realization.
* [checks/quarticpositive.py](checks/quarticpositive.py) excludes two full quartic orbits in a positive realization, using the projections, the second indicator lattice and character inversion.
* [checks/quarticbound.py](checks/quarticbound.py) bounds the positive quartic conductors and certifies the cyclic relative units.
* [checks/quarticrecover.py](checks/quarticrecover.py) recovers the dimension frames and tests the symmetric tensors, using [quarticlow.py](checks/quarticlow.py) for the rays and the supplementary spectra.
* [checks/quarticthird.py](checks/quarticthird.py) excludes two large supplementary codegrees in the positive quartic case by three rotation estimates.
* [checks/quarticprime.py](checks/quarticprime.py) tests the two places over five and seven and verifies the integral relations for two sevens.
* [checks/quarticfour.py](checks/quarticfour.py) tests the rational supplementary characters with a four using congruences on the trace of the global dimension.
* [checks/quarticconjugate.py](checks/quarticconjugate.py) treats conjugate characters of equal length in the presence of four and checks the local traces at sixteen.
* [checks/quarticdyadic.py](checks/quarticdyadic.py) uses a local column at two to bound the larger quadratic codegree when a rational character has dyadic valuation one.
* [checks/quarticsix.py](checks/quarticsix.py) checks the scalar bounds and remaining lengths after the two local columns at six.
* [checks/quarticrat.py](checks/quarticrat.py) tests the four rational supplementary rows up to the two triples beginning with two eights in Theorem 294.1.
* [checks/quarticeightnine.py](checks/quarticeightnine.py) tests two eights and a nine using the sum of the two eights, the local Weyl element and both parts of the third rotation.
* [checks/quarticthreeeight.py](checks/quarticthreeeight.py) checks the three-eights argument with a longer row, including the minimum one-norm for each remaining array.
* [checks/quarticequal.py](checks/quarticequal.py) checks the primitive dyadic trace forms and the possible Fourier modes for four eights.
* [checks/quarticlong.py](checks/quarticlong.py) checks the estimates for orbits of three and four characters with rational codegrees.
* [checks/quartictwopairs.py](checks/quartictwopairs.py) tests two pairs of conjugate rows at rational lengths and the resulting fields at two.
* [checks/quarticonepair.py](checks/quarticonepair.py) checks the rational lengths with one quadratic orbit and the paired trace congruences for two short lists.
* [checks/quarticrationalend.py](checks/quarticrationalend.py) excludes the last rational supplementary lengths by a trace test, three convex hulls, the indicator signs and the two orbit matrices.
* [checks/quarticlarger.py](checks/quarticlarger.py) bounds a quadratic pair next to a four using two rotations and a projection off induction.
* [checks/quarticbigpole.py](checks/quarticbigpole.py) bounds the last rational codegree in the presence of a four by an interval test and local partners.
* [checks/quarticfourbound.py](checks/quarticfourbound.py) reduces the bounded case of a supplementary four and a genuine quadratic pair to seventeen sets of lengths.
* [checks/quarticfifteen.py](checks/quarticfifteen.py) checks the three rational bounds on the simultaneous spectral estimates at conductor fifteen.
* [checks/quarticfifteencomplex.py](checks/quarticfifteencomplex.py) checks the complex third rotation, separation and thirteen rational inequalities at conductor fifteen.
* [checks/quarticfortybound.py](checks/quarticfortybound.py) checks the joint spectrum bounds at conductor forty and the estimate on the product of the other three reciprocals.
* [checks/a1.py](checks/a1.py) builds [checks/a1.cc](checks/a1.cc) and tests the quaternion associator from [checks/a1.txt](checks/a1.txt) by integer arithmetic.
* [checks/quartictwogenuine.py](checks/quartictwogenuine.py) bounds both genuine quadratic pairs, using two difference projections on the same spectral type.
* [checks/quarticeightsixteen.py](checks/quarticeightsixteen.py) checks the dyadic Fourier entries against seven inequalities at conductor sixteen.
* [checks/quarticotherorbit.py](checks/quarticotherorbit.py) treats the supplementary orbit of size four with repeated quadratic lengths.
* [checks/a2.py](checks/a2.py) generates and checks the graph intertwiners for No. 127 from [a2.cc](checks/a2.cc) and [a2.txt](checks/a2.txt).
* [checks/a3.py](checks/a3.py) checks the algebra, both cup rotations and the convolution estimate using [a3.cc](checks/a3.cc) and [a3.txt](checks/a3.txt) in addition to the inputs for No. 127.
* [checks/quarticsigned.py](checks/quarticsigned.py) provides an additional test using symmetric functions in the subcase where b/2 is even and at least six and the first elementary symmetric function is at most 26. The proof uses the general calculation below.
* [checks/quarticonegenuine.py](checks/quarticonegenuine.py) bounds both rational formal codegrees when the other two are quadratic conjugates.
* [checks/quarticboth.py](checks/quarticboth.py) excludes two orbits of unequal quadratic lengths by local tests and rotational estimates.
* [checks/quarticsignedgrid.py](checks/quarticsignedgrid.py) uses a common projection bound for a signed complement with rational lengths or rational evaluations, including a matrix block.
* [checks/a4.py](checks/a4.py) certifies No. 134 using [checks/a4.cc](checks/a4.cc) and the integer table [checks/a4.txt](checks/a4.txt) for the near-group category on seven invertibles at level 42.
* [checks/quarticlargesingle.py](checks/quarticlargesingle.py) checks the large quadratic pair beside two rational lengths, including the last joint spectral estimates.
* [checks/quarticsmallend.py](checks/quarticsmallend.py) finishes the spherical quartic case by computing the three rotation columns and checking the bounds from four short rows and joint spectral estimates. It uses twice the real part of the third trace.
* [checks/oct85.py](checks/oct85.py) tests the local Weyl compression at two and its joint bounds at conductor 85.
* [checks/quarticsignedlength.py](checks/quarticsignedlength.py) bounds the rational signed lengths at an involution.
* [checks/quarticsignedratio.py](checks/quarticsignedratio.py) tests quadratic ratios by the two quadratic unit recurrences.
* [checks/quarticsignedcycle.py](checks/quarticsignedcycle.py) tests the scalar ranges, supplementary lengths and indicators at a generator of the cyclic group.
* [checks/quarticsignedsame.py](checks/quarticsignedsame.py) tests equal signed pairs using the local and projected rotation conditions.
* [checks/quartictracedual.py](checks/quartictracedual.py) enumerates primitive quartic rays and the trace dual for the difference of the dimension reciprocals.
* [checks/oct140base.py](checks/oct140base.py) and [checks/oct140sign.py](checks/oct140sign.py) restrict the square classes at conductor 140 and bound the valuation at two.
* [checks/oct48.py](checks/oct48.py) invokes [checks/oct48.cc](checks/oct48.cc) and reads the rational multipliers in [checks/oct48.txt](checks/oct48.txt) for the exclusion at conductor 48.
* [checks/quarticsignednorm.py](checks/quarticsignednorm.py) bounds the ordinary supplementary quartic orbit and the smaller conjugates of the Perron dimension.
* [checks/quarticsignedheight.py](checks/quarticsignedheight.py) tests large Perron dimensions by valuations of differences of induction units.
* [checks/quarticsignedrange.py](checks/quarticsignedrange.py) uses the trace divisibilities for smaller Perron dimensions.
* [checks/quarticmovingratio.py](checks/quarticmovingratio.py) uses the joint twist-one projection at a moving quadratic pair and tests the two trace lists.
* [checks/quarticsignedescape.py](checks/quarticsignedescape.py) bounds the irrational signed supplement using joint projections and a subdivision into rational intervals.
* [checks/oct60base.py](checks/oct60base.py) checks the two local primes and the dyadic orders at conductor 60 with [oct60base.cc](checks/oct60base.cc) and [oct60base.txt](checks/oct60base.txt).
* [checks/quarticsignedrows.py](checks/quarticsignedrows.py) bounds the rational signed lengths and the fields at a small involution without assuming the two reciprocals equal.
* [checks/quarticsignedunits.py](checks/quarticsignedunits.py) tests the quadratic and relative units in the remaining 45 cases. The helper [quarticsignedunits.cc](checks/quarticsignedunits.cc) uses GMP for the products and remainders.
* [checks/oct60low.py](checks/oct60low.py) checks the three dyadic layers of [oct60low.cc](checks/oct60low.cc) and the two energy estimates of [oct60low.txt](checks/oct60low.txt) at conductor 60.
* [checks/quarticsignedgenerator.py](checks/quarticsignedgenerator.py) excludes a small pair at a cyclic generator when the complementary signed lengths are rational.
* [checks/quarticsignedequalnorm.py](checks/quarticsignedequalnorm.py) verifies the integer separating inequalities stored in [quarticsignedequalnorm.json](checks/quarticsignedequalnorm.json). To search again, the optional [quarticsignedequalnorm_find.py](checks/quarticsignedequalnorm_find.py) uses SciPy and NumPy.
* [checks/oct60half.py](checks/oct60half.py) checks the fourth rotation at conductor 60 with [oct60half.cc](checks/oct60half.cc) and the rational weights of [oct60half.txt](checks/oct60half.txt).
* [checks/quarticsignedfinite.py](checks/quarticsignedfinite.py) bounds the quartic intrinsic dimension, enumerates its primitive rays and solves the signed reciprocal equation for rational complementary codegrees.
* [checks/quarticsignedfinish.py](checks/quarticsignedfinish.py) completes the two lists by exact matrix tests, dimension quotients, products and residues.
* [checks/quarticsignedjoint.py](checks/quarticsignedjoint.py) pairs the rays in the two quartic projections when the ordinary mass is at least the signed mass. The 58 bounds in [quarticsignedjoint.json](checks/quarticsignedjoint.json) have exact linear certificates.
* [checks/oct60polar.py](checks/oct60polar.py) checks two local Verlinde coefficients at conductor 60 on the 18 possible orbits of mixed rows.
* [checks/quarticsignedspread.py](checks/quarticsignedspread.py) verifies the 264 certificates of [quarticsignedspread.json](checks/quarticsignedspread.json) for large complementary codegrees when the ordinary mass is smaller.
* [checks/quarticsignedmixed.py](checks/quarticsignedmixed.py) tests dimension quotients for the quadratic and rational supplementary lengths. The field and list calculations in [quarticsignedmixedfields.py](checks/quarticsignedmixedfields.py) and [quarticsignedmixedlists.py](checks/quarticsignedmixedlists.py) are run as part of this check.
* [checks/oct80.py](checks/oct80.py) runs [checks/oct80.cc](checks/oct80.cc) at conductor 80. The last ten cases use one common estimate with the two allowed pairs of masses checked separately.
* [checks/quarticsignedbalance.py](checks/quarticsignedbalance.py) checks the 1109 linear certificates in [quarticsignedbalance.json](checks/quarticsignedbalance.json) for the case of equal norms and the three smaller complementary lengths.
* [checks/quarticsignedpaired.py](checks/quarticsignedpaired.py) pairs the two projections using the 70 additional bounds in [quarticsignedpaired.json](checks/quarticsignedpaired.json) when the signed mass is larger.
* [checks/quarticplus.py](checks/quarticplus.py) uses [quarticplusfields.py](checks/quarticplusfields.py) and [quarticpluslists.py](checks/quarticpluslists.py) for the two final moments at rational and quadratic lengths when the ordinary sum is at least the signed sum.
* [checks/quarticlowerdegree.py](checks/quarticlowerdegree.py) checks the lower degree dimension rays, the seven lists and the bounds for a large quadratic length.
* [checks/quarticsignedbounded.py](checks/quarticsignedbounded.py) pairs two quartic orbits of signed characters and tests the strict Perron inequalities on the dimension quotient.
* [checks/oct60axis.py](checks/oct60axis.py) verifies the inequalities from [oct60axis.txt](checks/oct60axis.txt) for five further spectra at conductor 60.
* [checks/oct60three.py](checks/oct60three.py) checks multiplicity three and the row sums of the two rotation congruences at conductor 60.
* [checks/quarticsignedupper.py](checks/quarticsignedupper.py) generates the signed supplementary list first to force a second large conjugate.
* [checks/quarticboundedunits.py](checks/quarticboundedunits.py) runs the group and unit calculations for quadratic intrinsic dimension using [quarticbounded.py](checks/quarticbounded.py) and [quarticboundedbeta.py](checks/quarticboundedbeta.py).
* [checks/quarticfar.py](checks/quarticfar.py) uses the same indicator coordinates with intervals to exclude a large rational singleton.
* [checks/oct60gram.py](checks/oct60gram.py) uses [oct60gram.cc](checks/oct60gram.cc) and [oct60gram.txt](checks/oct60gram.txt) to test the Gram matrices and the local residues at conductor 60.
* [checks/oct105165.py](checks/oct105165.py) runs [oct105165.cc](checks/oct105165.cc) for the generated orders and the difference lattice, then verifies the Fourier bounds for 51 spectra at conductor 105 and 63 at conductor 165.
* [checks/quarticordinarylarge.py](checks/quarticordinarylarge.py) verifies the certificates in [quarticordinarylarge.json](checks/quarticordinarylarge.json) for the ordinary supplementary lengths when both signed orbits have a large entry.
* [checks/quarticfarpair.py](checks/quarticfarpair.py) verifies the interval calculation on the two shorter positions beside a long quadratic pair.
* [checks/quarticfarplaces.py](checks/quarticfarplaces.py) checks the three ordered pairs of conductors involving twelve outside (5,12).
* [checks/quartictransitive.py](checks/quartictransitive.py) checks 95 of 98 initial height bounds for the transitive signed supplement by direct Fourier estimates. For the remaining bounds and the finite calculation it uses [quartictransitivecuts.py](checks/quartictransitivecuts.py) and 502 exact certificates in [quartictransitive.json](checks/quartictransitive.json). The optional search program [quartictransitive_find.py](checks/quartictransitive_find.py) uses NumPy and SciPy. Run it on a copy if regenerating the certificate file.
* [checks/octpair120.py](checks/octpair120.py) runs [octpair120.cc](checks/octpair120.cc) on the two degree-eight fields of conductor 120 containing the cyclic quartic of conductor 15. It uses [octpair120.txt](checks/octpair120.txt) for the final rational bounds.
* [checks/quarticlong60.py](checks/quarticlong60.py) excludes the conductor pair (5,12) using [quarticlongcuts.py](checks/quarticlongcuts.py) and 151 exact certificates in [quarticlong60.json](checks/quarticlong60.json). The optional [quarticlong_find.py](checks/quarticlong_find.py) uses SciPy and NumPy to regenerate certificates. Run it on a copy.
* [checks/quarticgeneratorlarge.py](checks/quarticgeneratorlarge.py) checks the signed quadratic pair at a cyclic generator of the quartic field.
* [checks/quarticlong85.py](checks/quarticlong85.py) excludes (8,5) with 223 certificates in [quarticlong85.json](checks/quarticlong85.json). In both this test and the moving case below, the isolated nine can occur beside an ordinary eight. Use [quarticlong_find.py](checks/quarticlong_find.py) for optional regeneration.
* [checks/quarticinvolutionfixed.py](checks/quarticinvolutionfixed.py) tests the involution fixing every signed supplementary length when the intrinsic dimension has degree four.
* [checks/quarticinvolutionfar.py](checks/quarticinvolutionfar.py) checks the long supplementary lengths and the conductor intervals at a moving involution.
* [checks/quarticinvolutionfarther.py](checks/quarticinvolutionfarther.py) tests the 374 exact certificates in [quarticinvolutionfarther.json](checks/quarticinvolutionfarther.json) at those two conductor pairs. Use [quarticinvolutionfarther_find.py](checks/quarticinvolutionfarther_find.py) for optional regeneration.
* [checks/quarticgeneratorunits.py](checks/quarticgeneratorunits.py) uses [quarticgeneratormatrix.py](checks/quarticgeneratormatrix.py) and [quarticgeneratorunits.cc](checks/quarticgeneratorunits.cc) for the last cyclic quartic test. It needs a C++17 compiler.
* [checks/quarticlongresidue.py](checks/quarticlongresidue.py) checks the common dyadic residue for the long pair at eight with either degree of the intrinsic dimension.
* [checks/quarticinvolutionheight.py](checks/quarticinvolutionheight.py) uses [quarticinvolutionheight.cc](checks/quarticinvolutionheight.cc) and GMP to bound the three unit traces in six orientations.
* [checks/quarticinvolutionratios.py](checks/quarticinvolutionratios.py) generates the short signed tables in [quarticinvolutionlists.py](checks/quarticinvolutionlists.py) and checks the unit equations when an involution moves a pair.
* [checks/quarticlongordinary.py](checks/quarticlongordinary.py) checks the remaining ordinary orbits with supporting inequalities in [quarticlongordinary.json](checks/quarticlongordinary.json).
* [checks/octmultibase.py](checks/octmultibase.py) builds [octmultibase.cc](checks/octmultibase.cc) in a temporary directory and verifies the dyadic bound for the multiquadratic field of conductor 120.
* [checks/quarticlongfour.py](checks/quarticlongfour.py) proves the bound beside an ordinary four using [quarticlongfour.json](checks/quarticlongfour.json).
* [checks/quarticlongtwo.py](checks/quarticlongtwo.py) checks the two ordinary rational lengths beside a quadratic pair using [quarticlongtwo.json](checks/quarticlongtwo.json).
* [checks/quarticlonggrid.py](checks/quarticlonggrid.py) excludes the signed eight and sixteen without an ordinary four using [quarticlonggrid.json](checks/quarticlonggrid.json).
* [checks/quarticlongcross.py](checks/quarticlongcross.py) checks the ordinary plus and minus columns at four and eight with [quarticlongcross.json](checks/quarticlongcross.json).
* [checks/octmultiunits.py](checks/octmultiunits.py) verifies the global square classes and the upper precision bound. It compiles [checks/octmultiunits.cc](checks/octmultiunits.cc) using [checks/octmultibase.cc](checks/octmultibase.cc).
* [checks/quarticlongrational.py](checks/quarticlongrational.py) checks the rational supplementary lengths against [quarticlongrational.json](checks/quarticlongrational.json).
* [checks/quarticlongsixteen.py](checks/quarticlongsixteen.py) checks the two ordinary sixteens case at position 10 with [quarticlongsixteen.json](checks/quarticlongsixteen.json).
* [checks/quarticlongtriple.py](checks/quarticlongtriple.py) checks the three ordinary eights using [quarticlongtriple.json](checks/quarticlongtriple.json).
* [checks/octmultinext.py](checks/octmultinext.py) runs [octmultinext.cc](checks/octmultinext.cc) with [octmultinext.txt](checks/octmultinext.txt) to exclude the next dyadic level in the multiquadratic case.
* [checks/octmultianti.py](checks/octmultianti.py) runs [octmultianti.cc](checks/octmultianti.cc) to combine dyadic and odd-prime unit residues in conductor 120.
* [checks/octmultiseven.py](checks/octmultiseven.py) runs [octmultiseven.cc](checks/octmultiseven.cc) to check residues of center dimensions in the multiquadratic field of conductor 120.
* [checks/oct140real.py](checks/oct140real.py) tests the real subfield, unit ratios and dyadic Weyl entries at conductor 140.
* [checks/octmultisix.py](checks/octmultisix.py) runs [octmultisix.cc](checks/octmultisix.cc) to check the Verlinde moments and induction parity at dyadic valuation eight for the multiquadratic field of conductor 120.
* [checks/oct60gain.py](checks/oct60gain.py) checks the signed orbit and quartic norm tests at three using [oct60gain.cc](checks/oct60gain.cc) and [oct60base.cc](checks/oct60base.cc).
* [checks/oct140seven.py](checks/oct140seven.py) checks the trace lattices and the real signs for the exclusion of conductor 140.
* [checks/octforty.py](checks/octforty.py) runs the unit, order and center moment calculations at conductor 40 in [octforty.cc](checks/octforty.cc) with [octforty.hpp](checks/octforty.hpp).
* [checks/oct60pack.py](checks/oct60pack.py) excludes two orders of conductor sixty by the integral supports of the mode at five.
* [checks/octmultisecond.py](checks/octmultisecond.py) checks the upper list of forty orders at conductor 120 and dyadic valuation 15/2.
* [checks/oct40lower.py](checks/oct40lower.py) checks the dyadic orders, the rotations, and the exact bounds leaving forty-eight choices at conductor forty.
* [checks/oct40local.py](checks/oct40local.py) tests the cubic moments on the geometric vacuum block at two, at conductor forty.
* [checks/oct40angles.py](checks/oct40angles.py) checks the short list of directions for the primitive dyadic phases at forty.
* [checks/oct40two.py](checks/oct40two.py) verifies the direction bounds for simultaneous dyadic phases of order eight and sixteen at forty.
* [checks/oct40frames.py](checks/oct40frames.py) checks the common supports of the two local matrices on the twist-one positions at forty.
* [checks/oct40joint.py](checks/oct40joint.py) determines the sign restrictions on the remaining short orbits at forty.
* [checks/oct60cross.py](checks/oct60cross.py) excludes H(0,1) and H(1,0) at conductor sixty by three moments and second parity.
* [checks/oct60moments.py](checks/oct60moments.py) excludes class 1791 at valuation six using separating polynomials on eight orders.
* [checks/oct60fixed.py](checks/oct60fixed.py) excludes the fixed mode at fifteen and eight further orders at valuation five in square class 1791.
* [checks/oct60pairs.py](checks/oct60pairs.py) excludes fifteen of the sixteen orders for square classes 1201 and 1224 at conductor sixty.
* [checks/oct60sixend.py](checks/oct60sixend.py) finishes valuation six at conductor sixty by signed orbits and two trace lattices.
* [checks/oct60seven.py](checks/oct60seven.py) reduces the 73 dyadic orders for class 1670 to seven. It shares [checks/oct60scan.hpp](checks/oct60scan.hpp) with the calculation for classes 1201 and 1224.
* [checks/octmultiunittrace.py](checks/octmultiunittrace.py) tests the trace equation in seven quadratic units and the remaining moments at conductor 120 and valuation 15/2.
* [checks/oct60root.py](checks/oct60root.py) checks the obstruction from a global square root of five for class 1791 at conductor 60.
* [checks/oct60nonzero.py](checks/oct60nonzero.py) excludes zero phase-one masses at twelve and twenty by additive congruences in class 1670.
* [checks/octmultitop.py](checks/octmultitop.py) bounds the dyadic twist order by sixteen on the nine remaining orders at conductor 120 and valuation 15/2.
* [checks/octmultispectral.py](checks/octmultispectral.py) reduces the valuation 15/2 case at conductor 120 to five orders with seven equal signs and dyadic twist order sixteen.
* [checks/oct60angle.py](checks/oct60angle.py) verifies examples of the two weighted rotation tests on paired vectors in class 1791.
* [checks/oct60regular.py](checks/oct60regular.py) checks the norm and parity test on four pure rows, with the 512 projective residues.
* [checks/oct60wide.py](checks/oct60wide.py) uses the joint vacuum, a signed transfer and both paired tests to retain at most 48 orders in class 1791.
* [checks/oct60res.py](checks/oct60res.py) uses monomials, weighted rotations and exact phase costs in class 1670, leaving only order 59.
* [checks/octmultifour.py](checks/octmultifour.py) excludes valuation 11/2 at conductor 120 by joint Gram matrices, orbit sums and unit equations.
* [checks/octmultifivecase.py](checks/octmultifivecase.py) forces positive mass at eight at valuation six and conductor 120.
* [checks/octmultislope.py](checks/octmultislope.py) tests two radical coefficients of a regular orbit at precision 64.
* [checks/octmultishift.py](checks/octmultishift.py) uses a quadratic unit shift and the trace at 128 for the exceptional orbit.
* [checks/oct60quint.py](checks/oct60quint.py) excludes class 1670 at conductor 60 by exact phase costs and monomials up to degree five.
* [checks/oct60span.py](checks/oct60span.py) applies the character and rotation congruences in class 1791.
* [checks/octmultipair.py](checks/octmultipair.py) tests paired supports at precision 64 against a symmetric integral matrix.
* [checks/oct60energy.py](checks/oct60energy.py) tests second and third indicators at conductor 60. All seven signs agree.
* [checks/oct60top.py](checks/oct60top.py) determines the exact dyadic level at conductor 60.
* [checks/oct60separate.py](checks/oct60separate.py) uses the bounds on the mode of conductor five at dyadic level eight.
* [checks/oct60eighth.py](checks/oct60eighth.py) checks the directions on primitive eighth roots for pure support at conductor twenty.
* [checks/octmultifiveplus.py](checks/octmultifiveplus.py) excludes single active modes at valuation six by the joint replay with [checks/octmultifivecase.py](checks/octmultifivecase.py).
* [checks/oct60direction.py](checks/oct60direction.py) uses a second direction for the same conductor-twenty modes.
* [checks/octmulticross.py](checks/octmulticross.py) checks the odd matrix element at three at valuation 15/2.
* [checks/octmultisignpair.py](checks/octmultisignpair.py) tests the two real sign characters and the possible induction blocks at three and five.
* [checks/oct60contact.py](checks/oct60contact.py) tests the support of the fourth rotation against the geometric blocks at three.
* [checks/oct60miss.py](checks/oct60miss.py) uses the joint bound for the mode of conductor twelve.
* [checks/oct60twosupport.py](checks/oct60twosupport.py) checks the disjoint supports and their signatures for the complex pair at twenty.
* [checks/oct60twobound.py](checks/oct60twobound.py) applies the bound from the two real modes to the complex one.
* [checks/oct60twofive.py](checks/oct60twofive.py) uses the vanishing matrix coefficient at five.
* [checks/octmultifivepair.py](checks/octmultifivepair.py) couples the two active modes at valuation six by the local order, the angular bounds and the two rotation columns.
* [checks/oct60realpair.py](checks/oct60realpair.py) uses a common signature on the support of the two real modes.
* [checks/oct60squaremix.py](checks/oct60squaremix.py) checks the square of the odd inverse on a regular orbit.
* [checks/octmultifivecontact.py](checks/octmultifivecontact.py) checks which supports can meet induction at three, and tests the primitive phases at sixteen.
* [checks/octmultiparity.py](checks/octmultiparity.py) uses Frobenius–Schur signs to exclude the pair (2,3) at valuation 15/2.
* [checks/octmultigamma.py](checks/octmultigamma.py) compares the two support valuations for the pair (2,7).
* [checks/oct60fiveorbit.py](checks/oct60fiveorbit.py) tests the four entries at twist minus one and the resulting angular bounds.
* [checks/oct60positive.py](checks/oct60positive.py) excludes seven negative indicators by divisibility at three.
* [checks/oct60pairedcost.py](checks/oct60pairedcost.py) compares both phases at five and checks the rational thresholds.
* [checks/octmultirows.py](checks/octmultirows.py) checks the two auxiliary columns of conductor twelve at valuation 15/2.
* [checks/oct60tilt.py](checks/oct60tilt.py) tests the two angle bounds on the four positions at each twist.
* [checks/octmultiangles.py](checks/octmultiangles.py) checks 111 dual inequalities for the two orbits at valuation 15/2.
* [checks/oct60absorb.py](checks/oct60absorb.py) compares the two projections away from the block at three.
* [checks/oct60quarter.py](checks/oct60quarter.py) compares the two imaginary phases at five and tests the real ones for two more profiles.
* [checks/octmultigrid.py](checks/octmultigrid.py) excludes mixed signs at valuations 13/2 and 7 for conductor 120.
* [checks/oct60shared.py](checks/oct60shared.py) separates the last two supports of level eight on the pair at twenty.
* [checks/octmultipositive.py](checks/octmultipositive.py) tests the induction and vacuum congruences at precision 16 and doubles the off-induction moment lattice at precision 32.
* [checks/oct60fifthcontact.py](checks/oct60fifthcontact.py) combines the separation at five and the degree-four multiset test.
* [checks/oct60fourth.py](checks/oct60fourth.py) eliminates the first profile at conductor sixty using the regular orbit of the fourth rotation.
* [checks/octmultifiveodd.py](checks/octmultifiveodd.py) tests saturation at eight and twenty-four.
* [checks/octmultifivephase.py](checks/octmultifivephase.py) tests parity and projection on the two active supports.
* [checks/octmultifiveblocks.py](checks/octmultifiveblocks.py) checks the two exceptional profiles at order sixteen.
* [checks/octmultihigh.py](checks/octmultihigh.py) bounds the dyadic twist order at valuation thirteen halves.
* [checks/oct60fourphase.py](checks/oct60fourphase.py) tests simultaneous congruences at four dyadic phases at conductor sixty.
* [checks/oct60sixnorm.py](checks/oct60sixnorm.py) tests parity at the second rotation and four columns of squared norm six at conductor sixty.
* [checks/octmulticommon.py](checks/octmulticommon.py) checks the two valuations used to prove a common support for two primitive modes at conductor 120.
* [checks/oct60secondpair.py](checks/oct60secondpair.py) tests the four labels for the remaining half mass at conductor sixty.
* [checks/oct60period.py](checks/oct60period.py) checks the period-two row at conductor twelve and the resulting angular bound.
* [checks/octmultinonzero.py](checks/octmultinonzero.py) proves nonvanishing of four vacuum coefficients at dyadic valuation 13/2 in conductor 120.
* [checks/octmultithreeone.py](checks/octmultithreeone.py) checks the eight inequalities for a block of four induction labels at three.
* [checks/oct60twoangles.py](checks/oct60twoangles.py) checks the joint bounds for two further profiles with four positions on each support.
* [checks/octmultiallcoeff.py](checks/octmultiallcoeff.py) checks the remaining three vacuum coefficients and the resulting biquadratic norm.
* [checks/oct60dichotomy.py](checks/oct60dichotomy.py) checks the support dichotomy at three and the cost at five.
* [checks/octmultifiveangular.py](checks/octmultifiveangular.py) checks the angular inequalities at twelve and eight and the possible joint supports.
* [checks/oct60ynorm.py](checks/oct60ynorm.py) checks the norm and parity restrictions on the second rotation at twelve.
* [checks/octmultifiveone.py](checks/octmultifiveone.py) verifies the common angular bound at the three modes unramified at five.
* [checks/octmultiupper.py](checks/octmultiupper.py) verifies the upper bound on the order of the dyadic twist at valuation seven.
* [checks/octmultinormal.py](checks/octmultinormal.py) verifies the normal basis at valuation seven, including the final norm obstruction.
* [checks/oct60contactpair.py](checks/oct60contactpair.py) verifies the three pairs of residues in the remaining norm-six test.
* [checks/oct60fullorbit.py](checks/oct60fullorbit.py) verifies the regular orbit and the integral second rotation at order index 61.
* [checks/octmultilow.py](checks/octmultilow.py) computes the joint projection and signed lifts at dyadic order sixteen.
* [checks/octmultiwave.py](checks/octmultiwave.py) tests induction at three on the common support for twenty-four and one hundred and twenty.
* [checks/octmultilight.py](checks/octmultilight.py) checks the additional energy bounds at dyadic order sixteen.
* [checks/oct60transitive.py](checks/oct60transitive.py) compares two orthogonal columns restricted to a transitive orbit.
* [checks/octmultisparse.py](checks/octmultisparse.py) applies the center moment equations to the projected lattices at order sixteen.
* [checks/octmultifivenorm.py](checks/octmultifivenorm.py) applies the ratio tests to the joint supports at valuation six.
* [checks/octmultifivetriple.py](checks/octmultifivetriple.py) checks the three columns of the eighth rotation at valuation six.
* [checks/oct60doublebudget.py](checks/oct60doublebudget.py) checks the last involution at two scales at order index 32.
* [checks/octmultiedge.py](checks/octmultiedge.py) checks the evenness criterion and the primitive entries at valuation seven.
* [checks/octmultiwavepeak.py](checks/octmultiwavepeak.py) tests the sharp primitive coefficients for modes 24 and 120.
* [checks/octmultisection.py](checks/octmultisection.py) checks both families of moment congruences on proper supports at valuation seven.
* [checks/oct60contactcost.py](checks/oct60contactcost.py) checks the two compressed columns and the costs at order index 59.
* [checks/octmultifiveseven.py](checks/octmultifiveseven.py) tests four equal masses on the last dyadic level at valuation six.
* [checks/octmultilift.py](checks/octmultilift.py) restores the signed coefficients at valuation seven and tests three rotations together.
* [checks/octmultialone.py](checks/octmultialone.py) excludes the single primitive mode of conductor eight at valuation seven.
* [checks/oct60quantum.py](checks/oct60quantum.py) checks the quantized contact norms at order index 38.
* [checks/oct60halfstep.py](checks/oct60halfstep.py) tests the half-mass contact at order indices 32 and 38.
* [checks/octmultiwaverows.py](checks/octmultiwaverows.py) checks the rows of the common support at 24 and 120 and their sign characters.
* [checks/octmultiwavefull.py](checks/octmultiwavefull.py) tests the last full orbit of eight on the common support at 24 and 120.
* [checks/octmultiwaveblock.py](checks/octmultiwaveblock.py) tests the geometric block at three and the signs at twenty-four.
* [checks/octmultifork.py](checks/octmultifork.py) checks the support at eight and its companions at valuation seven, including the two half masses with a loss of 1/8 at five. Both this test and [checks/octmultialone.py](checks/octmultialone.py) use the row equations in [checks/octmultilossrow.cc](checks/octmultilossrow.cc).
* [checks/octmultiregular.py](checks/octmultiregular.py) checks orbit constraints at four further pairs of conductors.
* [checks/octmultiwaveend.py](checks/octmultiwaveend.py) excludes the pair 24,120 by the two additional columns at 8 and 40.
* [checks/oct60imaginary.py](checks/oct60imaginary.py) excludes the remaining thirty tuples with zero first mass at five.
* [checks/octmultitriple.py](checks/octmultitriple.py) bounds the orbit sizes at eight with two other half masses at valuation seven.
* [checks/octmultiextra.py](checks/octmultiextra.py) checks the remaining case with a primitive mass at sixty at dyadic valuation thirteen halves.
* [checks/oct60twopure.py](checks/oct60twopure.py) applies the odd Weyl product to the short supports at five.
* [checks/octmultishortgroups.py](checks/octmultishortgroups.py) restricts short orbits for the three pairs involving conductor eight.
* [checks/oct60twotype.py](checks/oct60twotype.py) uses the same local character on the two four-entry supports.
* [checks/oct60jointsecond.py](checks/oct60jointsecond.py) excludes the remaining order of index thirty-two by two simultaneous bounds.
* [checks/octmultisplit.py](checks/octmultisplit.py) uses a stable input of support four on the second and fourth rotations.
* [checks/octmultieightgroup.py](checks/octmultieightgroup.py) rules out nonunit dimensions on the common supports of the three pairs involving eight.
* [checks/oct60project.py](checks/oct60project.py) uses the geometric blocks at three and five to bound the spectral weights.
* [checks/octmultifiveequal.py](checks/octmultifiveequal.py) checks the common primitive masses at valuation six, for conductors 24 and 120.
* [checks/octmultifiveend.py](checks/octmultifiveend.py) excludes the final mass profile at valuation six by summing the contact estimates.
* [checks/octmultimirror.py](checks/octmultimirror.py) restricts two half masses by their common support at valuation seven.
* [checks/octmultimirrorbound.py](checks/octmultimirrorbound.py) bounds the contribution of a regular orbit at valuation seven.
* [checks/octmultieightunit.py](checks/octmultieightunit.py) excludes regular orbits of units at the three pairs involving eight.
* [checks/oct60indicator.py](checks/oct60indicator.py) uses the second indicators of the center to eliminate the remaining tuples on order 18.
* [checks/octmultiquarter.py](checks/octmultiquarter.py) tests the unequal primitive masses at eight and sixty and checks the remaining real inequality.
* [checks/octmultidual.py](checks/octmultidual.py) classifies the possible signatures on the smaller groups at valuation seven.
* [checks/octmulticode.py](checks/octmulticode.py) combines the blocks at three and the angular tests at valuation seven.
* [checks/octmultiquarters.py](checks/octmultiquarters.py) tests two quarter masses and the necessary contact at three.
* [checks/octmultieightshort.py](checks/octmultieightshort.py) excludes the pair of conductors eight and forty at valuation thirteen halves.
* [checks/octmultisymmetric.py](checks/octmultisymmetric.py) checks symmetry and the projected column at twelve for the two remaining common supports at valuation seven.
* [checks/octmultihalfpair.py](checks/octmultihalfpair.py) uses the two vacuum columns and the contact at three for the half masses at eight and sixty.
* [checks/octmultihalfentry.py](checks/octmultihalfentry.py) tests the remaining first minimum and contact with induction at three for half masses at eight and sixty.
* [checks/octmultieightthree.py](checks/octmultieightthree.py) excludes the pair eight and one hundred twenty by three simultaneous coefficient equations.
* [checks/octmulticlip.py](checks/octmulticlip.py) uses the denominator of the vacuum column to tighten the order at valuation seven.
* [checks/oct60split.py](checks/oct60split.py) uses two four-element orbits and the cost at fifteen to exclude order index 38.
* [checks/octmultieightangle.py](checks/octmultieightangle.py) checks the two projections on the orbits at eight and twenty-four and eight angular bounds.
* [checks/octmultitag.py](checks/octmultitag.py) tests the projective signatures of the remaining groups on the common support at valuation seven.
* [checks/octmultiweights.py](checks/octmultiweights.py) applies indicator, signature and angular restrictions to the common supports at valuation seven.
* [checks/oct60unitary.py](checks/oct60unitary.py) uses the projection at five to exclude the last two tuples and settle conductor sixty.
* [checks/octmultiscale.py](checks/octmultiscale.py) uses the coefficient at five and weighted angular tests at valuation seven.
* [checks/octmultiunequal.py](checks/octmultiunequal.py) excludes the last forty unequal masses 3/4 and 1/4 at eight and sixty.
* [checks/octmultiquartersigned.py](checks/octmultiquartersigned.py) excludes the remaining two quarter masses at eight and sixty by integral row and scalar congruences.
* [checks/octmultihalfjoint.py](checks/octmultihalfjoint.py) excludes the 488 remaining half masses at eight and sixty using two projections and a scalar congruence.
* [checks/octmultifourmasses.py](checks/octmultifourmasses.py) excludes the four positive masses with primitive contributions at both twelve and sixty.
* [checks/octmultieightprime.py](checks/octmultieightprime.py) uses the leading characters at five for the two orbits at eight and twenty-four.
* [checks/octmultimixed.py](checks/octmultimixed.py) excludes three patterns with positive primitive masses at both sixty and one hundred twenty.
* [checks/octmultiproper.py](checks/octmultiproper.py) checks the proper supports at saturation of the first coefficient at eight.
* [checks/octmultithreecontact.py](checks/octmultithreecontact.py) tests contact at three and excludes the two remaining patterns involving twenty-four with positive primitive mass at sixty.
* [checks/octmultieightfinish.py](checks/octmultieightfinish.py) excludes the last row for eight and twenty-four on two energy intervals.
* [checks/octmultithreehalves.py](checks/octmultithreehalves.py) excludes the three half masses and completes the exclusion at valuation 13/2.
* [checks/octmultisolitary.py](checks/octmultisolitary.py) excludes the isolated primitive mode at twenty-four.
* [checks/octmultipairsieve.py](checks/octmultipairsieve.py) treats the denominators for three more pairs of half masses.
* [checks/octmultimatchangle.py](checks/octmultimatchangle.py) uses [checks/octmultimatchangle.txt](checks/octmultimatchangle.txt) to check the angular bounds on the common support at valuation seven.
* [checks/octmultipartial.py](checks/octmultipartial.py) checks the two mixed sums and completes the second column at valuation seven.
* [checks/octmultibranches.py](checks/octmultibranches.py) combines the alternatives at valuation seven and checks the overlap.
* [checks/octmultipairorbit.py](checks/octmultipairorbit.py) checks regular groups for the three further pairs with [checks/octmultipairorbit.cc](checks/octmultipairorbit.cc) and [checks/octmultipairorbit.txt](checks/octmultipairorbit.txt).
* [checks/octmultithreehalf.py](checks/octmultithreehalf.py) checks the three half masses at valuation seven with [checks/octmultithreehalf.cc](checks/octmultithreehalf.cc).
* [checks/octmultiadjoint.py](checks/octmultiadjoint.py) restores the coordinates on the first support and checks the adjoint at rotation two with [checks/octmultiadjoint.cc](checks/octmultiadjoint.cc).
* [checks/octmultipairrows.py](checks/octmultipairrows.py) applies second rotations to regular groups with [checks/octmultipairrows.cc](checks/octmultipairrows.cc).
* [checks/octmultimatchgram.py](checks/octmultimatchgram.py) checks the two rotations and adjoints on common supports with [checks/octmultimatchgram.cc](checks/octmultimatchgram.cc).
* [checks/octmultibalance.py](checks/octmultibalance.py) checks the radical coefficient and signatures on the first support with [checks/octmultibalance.cc](checks/octmultibalance.cc).
* [checks/octmultithreegram.py](checks/octmultithreegram.py) checks the rotations and global ratios at the three half masses with [checks/octmultithreegram.cc](checks/octmultithreegram.cc).
* [checks/octmultipairtags.py](checks/octmultipairtags.py) checks signatures and energy for the further pairs with [checks/octmultipairtags.cc](checks/octmultipairtags.cc) and [checks/octmultipairtags.txt](checks/octmultipairtags.txt).
* [checks/octmulticoordtest.py](checks/octmulticoordtest.py) checks coordinate parity on the first support with [checks/octmulticoordtest.cc](checks/octmulticoordtest.cc).
* [checks/octmultithreefinish.py](checks/octmultithreefinish.py) excludes the three half masses with [checks/octmultithreefinish.cc](checks/octmultithreefinish.cc).
* [checks/octmultimatchmix.py](checks/octmultimatchmix.py) checks mixed moments and coordinates on common supports with [checks/octmultimatchmix.cc](checks/octmultimatchmix.cc).
* [checks/octmultiscalar.py](checks/octmultiscalar.py) checks mixed moments on the first support with [checks/octmultiscalar.cc](checks/octmultiscalar.cc).
* [checks/octmultimatchend.py](checks/octmultimatchend.py) excludes the first denominator case by the local difference and energy tests with [checks/octmultimatchend.cc](checks/octmultimatchend.cc).
* [checks/octmultipairsmall.py](checks/octmultipairsmall.py) excludes smaller groups for the further pairs with [checks/octmultipairsmall.cc](checks/octmultipairsmall.cc).
* [checks/octmultipairregular.py](checks/octmultipairregular.py) excludes the regular groups for the further pairs with [checks/octmultipairregular.cc](checks/octmultipairregular.cc).
* [checks/octmultiexception.py](checks/octmultiexception.py) checks the exceptional lists on the first support with [checks/octmultiexception.cc](checks/octmultiexception.cc).
* [checks/octmultirational.py](checks/octmultirational.py) checks the two coefficients in the rationality argument for disjoint supports.
* [checks/octmultilosspair.py](checks/octmultilosspair.py) checks two half masses with a loss at five using [checks/octmultilosspair.cc](checks/octmultilosspair.cc).
* [checks/octmultilossangle.py](checks/octmultilossangle.py) checks the angle bounds in [checks/octmultilossangle.txt](checks/octmultilossangle.txt) for single groups of eight with a loss at five.
* [checks/octmultipairsaturate.py](checks/octmultipairsaturate.py) verifies Gram equalities for the three further pairs with [checks/octmultipairsaturate.cc](checks/octmultipairsaturate.cc).
* [checks/octmultilosstags.py](checks/octmultilosstags.py) checks the smaller groups with a loss at five using [checks/octmultilosstags.cc](checks/octmultilosstags.cc) and [checks/octmultilosstags.txt](checks/octmultilosstags.txt).
* [checks/octmultipairwhole.py](checks/octmultipairwhole.py) checks both supports on the further pairs using [checks/octmultipairwhole.cc](checks/octmultipairwhole.cc).
* [checks/octmultilossclose.py](checks/octmultilossclose.py) checks the last common supports with a loss at five in [checks/octmultilossclose.cc](checks/octmultilossclose.cc).
* [checks/octmultihalfsigns.py](checks/octmultihalfsigns.py) checks the difference at eight for nonintegral columns with [checks/octmultihalfsigns.cc](checks/octmultihalfsigns.cc).
* [checks/octmultipairnine.py](checks/octmultipairnine.py) excludes the integral further pair at binary indices two and seven with [checks/octmultipairnine.cc](checks/octmultipairnine.cc).
* [checks/octmultidisjoint.py](checks/octmultidisjoint.py) checks the second disjoint support using [checks/octmultidisjoint.cc](checks/octmultidisjoint.cc).
* [checks/octmultiintegralpair.py](checks/octmultiintegralpair.py) excludes integral first columns with companion seven in [checks/octmultiintegralpair.cc](checks/octmultiintegralpair.cc).
* [checks/octmultilossadj.py](checks/octmultilossadj.py) checks denominator eight with loss at five using [checks/octmultilossadj.cc](checks/octmultilossadj.cc).
* [checks/octmultilossq.py](checks/octmultilossq.py) checks the estimates for two half masses with loss using [checks/octmultilossq.txt](checks/octmultilossq.txt).
* [checks/octmultidisjointangle.py](checks/octmultidisjointangle.py) checks the odd residues and signed estimates using [checks/octmultidisjointangle.cc](checks/octmultidisjointangle.cc) and [checks/octmultidisjointangle.txt](checks/octmultidisjointangle.txt).
* [checks/octmultipairmixed.py](checks/octmultipairmixed.py) checks the weighted mixed powers in [checks/octmultipairmixed.cc](checks/octmultipairmixed.cc).
* [checks/octmultisevenrows.py](checks/octmultisevenrows.py) verifies the seven certificates in [checks/octmultisevenrows.txt](checks/octmultisevenrows.txt).
* [checks/octmultiflat.py](checks/octmultiflat.py) checks the second support modulo four with [checks/octmultiflat.cc](checks/octmultiflat.cc).
* [checks/octmultihalfrow.py](checks/octmultihalfrow.py) checks the shape of the nonintegral support with [checks/octmultihalfrow.cc](checks/octmultihalfrow.cc).
* [checks/octmultipairjoint.py](checks/octmultipairjoint.py) matches the local supports with [checks/octmultipairjoint.cc](checks/octmultipairjoint.cc).
* [checks/octmultihalfclose.py](checks/octmultihalfclose.py) checks the 36 products with [checks/octmultihalfclose.cc](checks/octmultihalfclose.cc).
* [checks/octmultidifference.py](checks/octmultidifference.py) checks the seven difference bounds in [checks/octmultidifference.txt](checks/octmultidifference.txt).
* [checks/octmultipairpeak.py](checks/octmultipairpeak.py) checks the primitive phases with [checks/octmultipairpeak.cc](checks/octmultipairpeak.cc) and [checks/octmultipairpeak.txt](checks/octmultipairpeak.txt).
* [checks/octmultifixedphase.py](checks/octmultifixedphase.py) tests the diagonal at five with [checks/octmultifixedphase.cc](checks/octmultifixedphase.cc) and counts the union.
* [checks/octmultitwins.py](checks/octmultitwins.py) tests the four active modes with [checks/octmultitwins.cc](checks/octmultitwins.cc) and [checks/octmultitwins.txt](checks/octmultitwins.txt).
* [checks/octmultipairedshift.py](checks/octmultipairedshift.py) tests the shift by four on primitive phases and counts the union.
* [checks/octmultifourmodes.py](checks/octmultifourmodes.py) checks common parity in [checks/octmultifourmodes.cc](checks/octmultifourmodes.cc) and counts the four lists.
* [checks/octmultiphaseangle.py](checks/octmultiphaseangle.py) checks the two losses with [checks/octmultiphaseangle.txt](checks/octmultiphaseangle.txt) and counts the four lists.
* [checks/octmultisevencontact.py](checks/octmultisevencontact.py) checks contact and the four lists with [checks/octmultisevencontact.cc](checks/octmultisevencontact.cc) and [checks/octmultisevencontact.txt](checks/octmultisevencontact.txt).
* [checks/octmultisevenlead.py](checks/octmultisevenlead.py) checks the leading coefficient with [checks/octmultisevenlead.cc](checks/octmultisevenlead.cc) and [checks/octmultisevenlead.txt](checks/octmultisevenlead.txt).
* [checks/octmultiphaseorbits.py](checks/octmultiphaseorbits.py) checks the two paired orbits and counts the remaining lifts.
* [checks/octmultipairbalanced.py](checks/octmultipairbalanced.py) checks the balanced pair with [checks/octmultipairbalanced.cc](checks/octmultipairbalanced.cc) and counts the four lists.
* [checks/octmultifourparity.py](checks/octmultifourparity.py) checks parity using [checks/octmultifourparity.cc](checks/octmultifourparity.cc) and [checks/octmultifourparity.txt](checks/octmultifourparity.txt).
* [checks/octmultifourpure.py](checks/octmultifourpure.py) checks the four-mode primitive label and excludes regular common support.
* [checks/octmultiphasesplit.py](checks/octmultiphasesplit.py) counts the two disjoint profiles after separating the primitive columns.
* [checks/octmultiphaseclose.py](checks/octmultiphaseclose.py) verifies the three lines of residues at five using [checks/octmultiphaseclose.cc](checks/octmultiphaseclose.cc).
* [checks/octmultisevenshift.py](checks/octmultisevenshift.py) checks the quarter mass at eight using [checks/octmultisevenshift.cc](checks/octmultisevenshift.cc).
* [checks/octmultifourjoint.py](checks/octmultifourjoint.py) verifies the joint residue test with [checks/octmultifourjoint.cc](checks/octmultifourjoint.cc).
* [checks/octmultisevenbits.py](checks/octmultisevenbits.py) verifies the joint coordinate test with [checks/octmultisevenbits.cc](checks/octmultisevenbits.cc).
* [checks/octmultipairtransport.py](checks/octmultipairtransport.py) verifies transport with [checks/octmultipairtransport.cc](checks/octmultipairtransport.cc) and [checks/octmultipairtransport.txt](checks/octmultipairtransport.txt).
* [checks/octmultifouravoid.py](checks/octmultifouravoid.py) matches signatures with [checks/octmultifouravoid.cc](checks/octmultifouravoid.cc).
* [checks/octmultifourmesh.py](checks/octmultifourmesh.py) checks the primitive entries with [checks/octmultifourmesh.cc](checks/octmultifourmesh.cc).
* [checks/octmultifourgroups.py](checks/octmultifourgroups.py) checks two groups with [checks/octmultifourgroups.cc](checks/octmultifourgroups.cc).
* [checks/octmultifourfinish.py](checks/octmultifourfinish.py) tests two signed sums with [checks/octmultifourfinish.cc](checks/octmultifourfinish.cc) and [checks/octmultifourfinish.txt](checks/octmultifourfinish.txt).
* [checks/octmultiquarterloss.py](checks/octmultiquarterloss.py) verifies the small loss for three quarter profiles.
* [checks/octmultipairdefects.py](checks/octmultipairdefects.py) applies the vacuum row test with [checks/octmultipairdefects.cc](checks/octmultipairdefects.cc).
* [checks/octmultisevenpeak.py](checks/octmultisevenpeak.py) matches off-induction rows with [checks/octmultisevenpeak.cc](checks/octmultisevenpeak.cc).
* [checks/octmultiquarterframe.py](checks/octmultiquarterframe.py) verifies divisibilities and the type counts with [checks/octmultiquarterframe.cc](checks/octmultiquarterframe.cc).
* [checks/octmultiquarterthird.py](checks/octmultiquarterthird.py) checks the loss with a half mass at sixty.
* [checks/octmultisevenlow.py](checks/octmultisevenlow.py) checks the bounds and the contact test with [checks/octmultisevenlow.cc](checks/octmultisevenlow.cc).
* [checks/octmultisevenhigh.py](checks/octmultisevenhigh.py) checks two high-phase estimates with [checks/octmultisevenhigh.txt](checks/octmultisevenhigh.txt) and [checks/octmultisevenhigh.cc](checks/octmultisevenhigh.cc).
* [checks/octmultiquarterpropagate.py](checks/octmultiquarterpropagate.py) checks the hypotheses for propagation with [checks/octmultiquarterpropagate.cc](checks/octmultiquarterpropagate.cc).
* [checks/octmultiquarterfour.py](checks/octmultiquarterfour.py) verifies the induction congruences and denominator-four groups with [checks/octmultiquarterfour.cc](checks/octmultiquarterfour.cc).
* [checks/octmultisevenpieces.py](checks/octmultisevenpieces.py) checks the angular bounds and partial Weyl columns with [checks/octmultisevenpieces.txt](checks/octmultisevenpieces.txt) and [checks/octmultisevenpieces.cc](checks/octmultisevenpieces.cc).
* [checks/octmultisevenlastx.py](checks/octmultisevenlastx.py) checks three profiles with [checks/octmultisevenlastx.txt](checks/octmultisevenlastx.txt) and [checks/octmultisevenlastx.cc](checks/octmultisevenlastx.cc).
* [checks/octmultiquarterlink.py](checks/octmultiquarterlink.py) matches the three parts of a short column with [checks/octmultiquarterlink.cc](checks/octmultiquarterlink.cc).
* [checks/octmultisevenforty.py](checks/octmultisevenforty.py) checks the half unit at forty with [checks/octmultisevenforty.cc](checks/octmultisevenforty.cc).
* [checks/octmultiquarterglobal.py](checks/octmultiquarterglobal.py) checks the pairing of the four columns modulo two with [checks/octmultiquarterglobal.cc](checks/octmultiquarterglobal.cc).
* [checks/octmultipairisolate.py](checks/octmultipairisolate.py) separates the mixed pair at three with [checks/octmultipairisolate.cc](checks/octmultipairisolate.cc).
* [checks/octmultipairfive.py](checks/octmultipairfive.py) checks contact at five on the pair (3,7) with [checks/octmultipairfive.cc](checks/octmultipairfive.cc).
* [checks/octmultisevenloss.py](checks/octmultisevenloss.py) checks three half masses using [checks/octmultisevenloss.cc](checks/octmultisevenloss.cc) and [checks/octmultisevenloss.txt](checks/octmultisevenloss.txt).
* [checks/octmultisevenend.py](checks/octmultisevenend.py) checks the first rotation coordinates on the last profiles with losses.
* [checks/octmultiquartermatch.py](checks/octmultiquartermatch.py) matches the three groups at denominator four with [checks/octmultiquartermatch.cc](checks/octmultiquartermatch.cc).
* [checks/octmultipairtwoshift.py](checks/octmultipairtwoshift.py) tests the shift at five with [checks/octmultipairtwoshift.cc](checks/octmultipairtwoshift.cc) and [checks/octmultipairtwoshift.txt](checks/octmultipairtwoshift.txt).
* [checks/octmultiquarterequal.py](checks/octmultiquarterequal.py) checks the equal positive valuations at denominator four with [checks/octmultiquarterequal.cc](checks/octmultiquarterequal.cc).
* [checks/octmultiquarterlarge.py](checks/octmultiquarterlarge.py) excludes the primitive mass three quarters by the angular and energy bounds.
* [checks/octmultiquarterouter.py](checks/octmultiquarterouter.py) checks the pairings in the eighth and second rotations with [checks/octmultiquarterouter.cc](checks/octmultiquarterouter.cc).
* [checks/octmultipairtworanks.py](checks/octmultipairtworanks.py) uses [checks/octmultipairtworanks.cc](checks/octmultipairtworanks.cc) for the fixed rows and [checks/octmultipairtworanks.txt](checks/octmultipairtworanks.txt) for the bounds.
* [checks/octmultiquartergram.py](checks/octmultiquartergram.py) tests compressions on the three regular groups with [checks/octmultiquartergram.cc](checks/octmultiquartergram.cc).
* [checks/octmultiquarterfull.py](checks/octmultiquarterfull.py) tests saturation and the odd coefficients on the three regular groups with [checks/octmultiquarterfull.cc](checks/octmultiquarterfull.cc).
* [checks/octmultiquarterdouble.py](checks/octmultiquarterdouble.py) excludes denominator four with the doubled norm test in [checks/octmultiquarterdouble.cc](checks/octmultiquarterdouble.cc).
* [checks/octmultiquarterapart.py](checks/octmultiquarterapart.py) checks the leading coefficient at three on groups of mask 150 with [checks/octmultiquarterapart.cc](checks/octmultiquarterapart.cc).
* [checks/octmultipairtrace.py](checks/octmultipairtrace.py) tests the primitive quadratic moment with [checks/octmultipairtrace.cc](checks/octmultipairtrace.cc).
* [checks/octmultiquarternear.py](checks/octmultiquarternear.py) checks the lower bound at five used for the first two coordinates.
* [checks/octmultiquartercommon.py](checks/octmultiquartercommon.py) checks the fourth rotation used in the common parity argument.
* [checks/octmultiquartereight.py](checks/octmultiquartereight.py) excludes valuation zero on each group of eight for the four quarter masses.
* [checks/octmultiquarterangle.py](checks/octmultiquarterangle.py) bounds the sum of the squared errors of six columns outside induction.
* [checks/octmultiquarterzero.py](checks/octmultiquarterzero.py) rules out all four short columns being even by the local moments and the leading term at three.
* [checks/octmultiquarterminus.py](checks/octmultiquarterminus.py) rules out signature one at valuation zero by halving rows at negative indicators.
* [checks/octmultiquartercost.py](checks/octmultiquartercost.py) bounds the weighted squared errors and the simultaneous cost at eight and twenty-four.
* [checks/octmultiquarterpartner.py](checks/octmultiquarterpartner.py) identifies the possible negative partners of an active signature.
* [checks/octmultiquarterrealcost.py](checks/octmultiquarterrealcost.py) bounds the joint cost on the columns at conductors eight and forty.
* [checks/octmultiquarterreal.py](checks/octmultiquarterreal.py) checks the two residues at valuation four and the mixed product on the first real column.
* [checks/octmultiquartercharge.py](checks/octmultiquartercharge.py) bounds the remaining support at forty under the signature at twelve.
* [checks/octmultipairbudget.py](checks/octmultipairbudget.py) checks nine pairs of errors with [checks/octmultipairbudget.cc](checks/octmultipairbudget.cc) and [checks/octmultipairbudget.txt](checks/octmultipairbudget.txt).
* [checks/octmultiquarterclose.py](checks/octmultiquarterclose.py) matches the four supports against the vacuum with [checks/octmultiquarterclose.cc](checks/octmultiquarterclose.cc).
* [checks/octmultipairhigh.py](checks/octmultipairhigh.py) checks the shift with [checks/octmultipairhigh.cc](checks/octmultipairhigh.cc) and counts the remaining lifts with [checks/octmultipairlists.py](checks/octmultipairlists.py).
* [checks/octmultipairfinaleight.py](checks/octmultipairfinaleight.py) extracts the last profile at (2,3).
* [checks/octmultipaircontact.py](checks/octmultipaircontact.py) checks the normalized cubes at three with [checks/octmultipaircontact.cc](checks/octmultipaircontact.cc).
* [checks/octmultipairhalf.py](checks/octmultipairhalf.py) excludes nonzero Y120 at (2,7) with [checks/octmultipairhalf.cc](checks/octmultipairhalf.cc).
* [checks/octmultipairweak.py](checks/octmultipairweak.py) excludes integral supports on the last profile of (2,3), using [checks/octmultipairweak.cc](checks/octmultipairweak.cc) and [checks/octmultipairweak.txt](checks/octmultipairweak.txt).
* [checks/octmultipairshapes.py](checks/octmultipairshapes.py) checks the 63 shared group lists at (2,7), using [checks/octmultipairshapes.cc](checks/octmultipairshapes.cc) and [checks/octmultipairshapes.txt](checks/octmultipairshapes.txt).
* [checks/octmultipairlimits.py](checks/octmultipairlimits.py) checks the nine bounds on the last profile of (2,3).
* [checks/octmultipairweights.py](checks/octmultipairweights.py) counts the 14 lists remaining after the discrepancy square test.
* [checks/octmultipairresidue.py](checks/octmultipairresidue.py) checks the common residues on (2,3) with [checks/octmultipairresidue.cc](checks/octmultipairresidue.cc).
* [checks/octmultipairsigncost.py](checks/octmultipairsigncost.py) restricts the signed groups at (2,7) by angular costs with [checks/octmultipairsigncost.cc](checks/octmultipairsigncost.cc).
* [checks/octmultipairlocalsets.py](checks/octmultipairlocalsets.py) checks local rows and signatures at (2,3) with [checks/octmultipairlocalsets.cc](checks/octmultipairlocalsets.cc).
* [checks/octmultipairquartercost.py](checks/octmultipairquartercost.py) bounds two sums of squared errors at (2,3).
* [checks/octmultipairglobal.py](checks/octmultipairglobal.py) checks global moments and duality on (2,3) with [checks/octmultipairglobal.cc](checks/octmultipairglobal.cc).
* [checks/octmultipairtwocost.py](checks/octmultipairtwocost.py) verifies the two angular bounds on the double group at (2,3).
* [checks/octmultipaircodes.py](checks/octmultipaircodes.py) determines the unit classes and leading residues on the final common support using [checks/octmultipaircodes.cc](checks/octmultipaircodes.cc).
* [checks/octmultipairlastangle.py](checks/octmultipairlastangle.py) checks the four weighted errors and the final strict inequality for conductor 120.
* [checks/octmultifamilies.py](checks/octmultifamilies.py) verifies the affine sign conditions on all 54,517 families at valuation seven and tests the same partition against 84 lists.
* [checks/he40.py](checks/he40.py) and [checks/he40.cc](checks/he40.cc) verify the exact associator in [checks/he40.json](checks/he40.json) for No. 103. The data format and proof of the error bounds for reduction modulo primes are given below.

The replay tests the specified finite calculations. The structural arguments, uses of cited results and conclusions of the manuscript need separate mathematical review.

## Using the catalogue

The [proof index](PROOFS.md) gives both the classification argument and the construction for each ring. It also matches the numbering of this edition to that of version 3.

Table 1 has 134 entries. No. 103, key H40, is the ring of maximum multiplicity five over Fibonacci and semion. Its global dimension is the largest root of z⁴ − 560z³ + 10400z² − 64000z + 128000. The [third version](https://hexagonmath.org/2612.04377v3) has the same numbers 1–102. Its numbers 103–133 become 104–134. The four original construction problems A1, A2, A3 and A4 occur at Nos. 94, 127, 131 and 134. For No. 98 see Theorem 59.17 on page 425. No. 129 has key thirteen17N. In [rank8-rings.json](rank8-rings.json) the realized array follows Table 1 and the unresolved array is empty. Table 2 lists the thirteen fields of degree eight at even norm and the proof excluding each one.

Each grading record gives the components of the universal grading and its group table, both indexed from zero. C2_neutral_ranks lists the neutral rank for each surjection to the group of order two, with repetitions. An empty list means no such grading.

Each N[i][j][k] is the multiplicity of basis element k in i times j, with indices 0 through 7 and unit 0. The array dual is the involution. The lists invertibles and adjoint give basis indices, with the latter closed under products. The integer recognition is the invariant kappa in the introduction. It is injective on this file. An arbitrary ring with the same kappa still requires a based isomorphism check. The value D is the largest real root of dimension_polynomial. Its monic irreducible factor is minimal_polynomial. Both coefficient lists are in ascending order. The fields degree and norm give the degree and the absolute field norm of D. The field scale is an integer satisfying abs(scale - 10^8 D) < 1. The three TeX fields transcribe the dimension, model and source columns, with cross-reference labels from the LaTeX source.

For example, to extract the multiplication matrix of the second basis element in ring 41, run the following from the extracted verification folder.

    python3 -c 'import json; r=json.load(open("rank8-rings.json"))["realized"][40]; print(r["key"], r["N"][1])'

The numerical columns are recomputed from the model constructors and compared with the PDF source and with the JSON file. The JSON file is never used to generate the mathematical examples. The master replay includes this comparison. To check only the tables, run

    python3 -B checks/inventory.py

## Fibonacci and semion, No. 103

Huixuan He identified the error in the local character at two in Proposition 38.7 and described a two-orbit realization. The coefficients here were reconstructed independently. The realization can be verified directly from [checks/he40.py](checks/he40.py), [checks/he40.cc](checks/he40.cc), [checks/he40.json](checks/he40.json) and the shared header [checks/verification.hpp](checks/verification.hpp), without a search or census.

    python3 -B checks/replay.py he40

### Data format

Let $z=e^{2\pi i/120}$, $\phi=z^{12}+z^{-12}$, $h=\sqrt{\phi}>0$. Every real element of a cyclotomic field has only real conjugates, and a conjugate of $\phi$ is negative. Thus $1,h$ is a basis over $\mathbb Q(z)$. Conjugation sends $z$ to $z^{-1}$ and fixes $h$.

The six summands of $A$ in order are $1,f,f,g,gf,gf$. Labels $0,1,2,3$ denote $1,f,g,gf$, respectively. The map $U$ on $Ag$ is diagonal, with exponents of $z$ listed in the U field. They are $45,109,29,15,79,119$.

The V field gives the four blocks of the endomorphism of $g\oplus A^2$, in label order and in row-major order within blocks. A block at $r$ uses the lexicographically sorted pairs of summands of $A$ whose product contains $r$. In the $g$-block the single summand $g$ precedes the pairs. Thus the four block sizes are $10,16,11,16$. Each 65-integer row $(D,v_0,\ldots,v_{63})$ means

$$
  D^{-1}\sum_{j=0}^{31}z^j(v_j+h v_{j+32}).
$$

The metric field gives $a,b,c$ as rows $(D,u_0,\ldots,u_{15})$ representing

$$
  D^{-1}\left(u_0+\sum_{j=1}^{15}u_j(z^j+z^{-j})\right).
$$

Rational upper and lower bounds from Machin's formula and the alternating Taylor series give $a>0.1839,\ b>0.0324,\ c>0.0444$.

### Matrix tests

The associator on a triple of exterior generators $X$ has these two maps as its coefficients. For the associator on general triples, first move the third exterior coefficient to the left past the structure object of the first pair using the inverse braiding. When a generator index is zero, the map of structure objects is the canonical identity. The reduction to two equations follows from naturality and the hexagons as detailed in the manuscript.

The reverse braiding on $f^2$ is diagonal with entries $z^{48},z^{-36}$, and on $g^2$ it is $z^{-30}$. The semion recoupling is $-1$ on $ggg$. The Fibonacci recoupling is the real symmetric matrix with rows $(h^{-2},h^{-1})$ and $(h^{-1},-h^{-2})$ on $fff$ with target $f$. All other recouplings in each separate factor are identities.

* On $(g\oplus AA)g$, the test is $VBV=BTB$, suppressing the final tensor factor on $V$. Here $B$ is the identity on $gg$ and $1_A\otimes U$ on the other summand. The map $T$ acts by reverse braiding on the first two labels.
* On $Ag\oplus gA\oplus(AA)A$, the test is $CDC=DHD$. The map $C$ is $U\oplus(V\otimes1_A)$. The map $D$ is the identity on $gA$ and $1_A\otimes V$ on the two other summands after recoupling. The map $H$ uses reverse braiding on the first two labels, interchanging $Ag$ and $gA$. The sizes are $86,140,86,140$.
* The distinguished entry satisfies $xV_{g,g}=z^{-15}$, checked by direct reduction modulo $\Phi_{120}$, with $x=\phi^3+\phi(z^{15}+z^{-15})(z^6+z^{-6})$.
* For the metric test $V^*GV=G$, set $k=(1,b,c)$, $d=(1,\phi,\phi)$ and choose $q>0$ with $q^4=a/x^2$. Choose $\lambda_i$ of squared modulus $qk_i$ and $\lambda_{i+3}$ of squared modulus $d_i/(xqk_i)$ for $0\le i<3$. Let $L$ act by $\lambda_i\lambda_j$ on pairs and by 1 on the distinguished summand. Starting from $G=L^*L$, scale the first two blocks by $ab^2c^2/q^2$, the last two by $xbc$. The resulting weights are polynomials in the field parameters. Thus the test uses only the displayed field, and conjugating $V$ by $L$ gives the unitary associator.

### Why the modular tests are exact

For the entries of $V$, let $D$ be the least common multiple of all denominators, and $M$ the maximum of $D$ and twice the largest sum of absolute coefficients of a single entry of $DV$. For $a,b,c$ in their real basis let $E,N$ be the analogous quantities. Every embedding has $|h|,|h^{-1}|<\sqrt{2}$. After multiplying each matrix of either pentagon by $D$, every entry has modulus at most $16M$. Indeed, each column or row of a recoupling has at most two nonzero entries of modulus at most 2. The two recouplings around $1_A\otimes V$ therefore cost at most a factor of 16. After the metric scaling above, each weight times $E^7$ is integral with modulus at most $16N^7$ in every embedding. The additional factor $1,\phi,\phi^2$ or $x$ has modulus at most 16.

The pentagon differences multiplied by $D^3$ and the metric differences multiplied by $D^2E^7$ belong to $\mathbb Z[z,h]$. All their conjugates have modulus at most

$$
  2\cdot140^2(16M)^3\quad\text{and}\quad
  (140M^2+D^2)16N^7,
$$

respectively. The verifier selects distinct primes $p$ coprime to $DE$ until their product $P$ exceeds both bounds. Each is proved prime by trial division. Each admits 32 distinct primitive 120th roots and two distinct square roots of $z^{12}+z^{-12}$ at each such root. All 64 evaluations are checked. Conjugate coefficients are evaluated at the inverse root with the same value of $h$. Every dot product in the C++ kernel has at most 140 terms, each below $250000000^2$. The entire sum fits into an unsigned 64-bit integer.

Vanishing in all 64 evaluations implies vanishing of the polynomial coefficients modulo $p$ by interpolation first in $h$, then in $z$. Hence each cleared difference divided by $P$ is an algebraic integer. All its conjugates have modulus less than one, forcing its norm to be zero. The present table passes $`54\,725`$ pentagon and 733 metric entries at 21 primes, totaling 1,344 residue maps.

## Centers and modular data

[B2-center.json](B2-center.json) contains the unique possible positive center data in Sections 138 and 139. Theorem 184.1 identifies the category of No. 133, called B2 in earlier drafts, with the even part of [Theorem 3.1](https://github.com/sebastienpalcoux/grothendieck-ring-classification/blob/main/manuscripts/revised/rank8-subfactors/Seven_subfactors.pdf#page=3). The algebra of Theorem 138.1 is given by unit induction in its center. The first eight entries of labels specify the induction of the unit. The two plus and minus labels in each pair are dual. Each entry of S56 gives the coefficients of 56 times the normalized modular matrix in the basis of powers 0 through 5 of exp(2 pi i / 7). Each T14 entry is an exponent of exp(2 pi i / 14). The row F[i] gives the multiplicities in the forgotten image in the basis order of No. 133. The multiplication convention for N is the same as in [rank8-rings.json](rank8-rings.json). Run python3 -B [checks/cubicdata.py](checks/cubicdata.py) to reconstruct and compare all these entries.

[A1-centralizer.json](A1-centralizer.json) gives the modular matrices and the fusion rules forced in the rank-twenty problem of Theorem 185.1. The quaternion construction (No. 94, formerly A1) realizes these data and the connected algebra. The convention is described in the file.

[A23-centralizer.json](A23-centralizer.json) gives the common modular data forced by Theorem 187.1. Both restriction matrices are in the corresponding bases of [rank8-rings.json](rank8-rings.json). Nos. 127 and 131 realize both algebra conditions on B in one Morita class. The labels A2 and A3 identify the original candidates.

[Q24-center.json](Q24-center.json) gives the two possibilities of rank 26 with three choices of marked induction, in the notation of Section 207. All give nonnegative integral restriction maps to both Q2 and Q4, realized as Nos. 124 and 128.

[rank26.json](rank26.json) gives the realized L0 datum and all three restriction maps with the simultaneous ordering of Theorem 210.1. Q2 and Q4 share P, Pprime, A, B, H0 and H2. Induction of the unit for Q17 is P + Pprime + 2A + H1 + E1. For exact S entries use the coefficients in the indicated basis divided by 468. All exponents are modulo 156.

## Optional comparison with the Anyon Atlas

The classification and its main verification need no data from this catalogue. To reproduce just the independent comparison, use [checks/compare_anyon.py](checks/compare_anyon.py) with the command `python3 -B checks/compare_anyon.py --online` with network access. It requests public bosonic records from anyonatlas.org, checks the November 2026 edition by SHA-256 and compares the exact S and T entries in the two matches. The program also accepts a directory of saved inputs as explained in its docstring. It is deliberately separate from [checks/run.py](checks/run.py).

## Algebra presentations over positive Fibonacci Hecke categories

The file [ade-models.json](ade-models.json) indexes 48 connected separable algebras on 44 underlying objects, with labelled sources. Each record contains an oriented matching graph and an orbit of base points. Each phase exponent in that record specifies one algebra class, using the reference bases of Huixuan He, Morita equivalence for Fibonacci Hecke categories of finite ADE type, Tables 2 and 3. Multiplication is internal composition on the indicated module. Numerical multiplication matrices for the algebras are not part of this file. The based ring of bimodules is given in full in [rank8-rings.json](rank8-rings.json) under the specified number. Running python3 -B [checks/ade.py](checks/ade.py) checks all the return coefficients, recovers each rooted graph from its object, and verifies the counts. The categorical classification of the lifts is an input.
