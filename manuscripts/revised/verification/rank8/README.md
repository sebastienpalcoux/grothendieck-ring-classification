# Rank eight · Verification files

The [revised manuscript](../../rank8.pdf) gives 131 realized rings, including all 114 nonsimple rings. The remaining issue is exhaustiveness for simple commutative rings of even norm in degrees four and eight. No rank-eight census is required for the proofs.

Download the [reproduction archive](../rank8-reproduction.zip) and extract it into an empty directory, or use this directory directly. Run the commands below from the directory containing this file. The fragments [models.tex](models.tex) and [pending.tex](pending.tex) supply Tables 1 and 2. The [catalogue](rank8-rings.json) gives all 131 multiplication tensors in Table 1 order. The [standalone TeX source](../../rank8.tex) incorporates both tables.

## Replaying the exact checks

Use Python 3.10 or later with its standard library. Nos. 94, 125, 128 and 131 also use a C++17 compiler with signed 128-bit integers (__int128), invoked as c++ or selected via CXX. For Nos. 125 and 128 the compiler should support either long double with at least 64 bits of significand or __float128. The graph constructions at multiplicities 4, 10, 16 and 27, the checks at ranks 20, 26 and 36 and the quartic Thue equations and the primality checks on Fibonacci and Lucas divisors also use PARI/GP (tested with 2.17.3) with gp on PATH. No internet access or external database is needed for the replay.

    python3 -B checks/run.py

The checks halt on a failed equality or inequality. The driver disallows disabled assertions, compares the transcript to [checks/expected.txt](checks/expected.txt) and reports success only if they agree. The expected transcript is used for comparison at the end. It supplies no mathematical inputs. Individual calculation files can also be run directly with Python. Section “Exact calculations supplied with the manuscript” explains how to audit the checks and where each enters the proofs.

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
* [checks/ncmoving.py](checks/ncmoving.py) checks the signed determinant and the second irrational scalar pair in the quadratic matrix case.
* [checks/psecond.py](checks/psecond.py) repeats the simultaneous Pell test at the second orbit and checks its integral bases and second rotations.
* [checks/pthue.py](checks/pthue.py) evaluates two sums at level eight and solves the quartic norm equations with the certified option of PARI/GP.
* [checks/twoeight.py](checks/twoeight.py) eliminates difference two in the commutative case with four fixed objects.
* [checks/twozero.py](checks/twozero.py) checks the cubic height and the projected second indicators in the four-fixed-point case.
* [checks/twosign.py](checks/twosign.py) checks the signed and ordinary quadratic spectra with two negative codegrees four.
* [checks/twoforms.py](checks/twoforms.py) cuts off the extra denominator and tests the four compressed forms.
* [checks/twoextra.py](checks/twoextra.py) compares the three remaining positive codegrees and the extra label.
* [checks/tworanges.py](checks/tworanges.py) bounds the two extra codegrees and tests the common vacuum costs.
* [checks/twostatic.py](checks/twostatic.py) completes the four static shared rows by projections and linear congruences.
* [checks/twomove.py](checks/twomove.py) bounds moving shared pairs and solves the final quadratic dimension equations.
* [checks/threecubic.py](checks/threecubic.py) checks the cubic trace bound and the four second-rotation values at conductor seven.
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
* [checks/freeminus.py](checks/freeminus.py) tests the projection on the two orbits and the two short signed tensor problems for repeated quadratic pairs.
* [checks/freedescent.py](checks/freedescent.py) compares signed and ordinary dimension rays and tests the signed negative list at a free involution in degree four.
* [checks/freetail.py](checks/freetail.py) uses outward integer intervals for the two small reciprocal positions at the same involution.
* [checks/freefive.py](checks/freefive.py) solves the norm conditions for a Fibonacci vector of denominator three.
* [checks/freeqd.py](checks/freeqd.py) checks the two quadratic factors in the descent argument for a free involution.
* [checks/freeqa.py](checks/freeqa.py) checks the positive and negative four-row tensors with rational supplementary lengths in quadratic degree.
* [checks/freeqm.py](checks/freeqm.py) constructs the 500 rational planes at discriminant five with two moving pairs in the free quotient.
* [checks/fibquad.py](checks/fibquad.py) checks the two small signed lengths and the quadratic calculation with a single Fibonacci generator.
* [checks/fiboct.py](checks/fiboct.py) checks the degree-eight conductor test with Fibonacci, two local matrices over the fifth cyclotomic field and the conditional second moment.
* [checks/fibdual.py](checks/fibdual.py) excludes a supplementary nonreal pair over Fibonacci in degree four by interval bounds and an exact norm calculation.
* [checks/fibequal.py](checks/fibequal.py) excludes repeated residual signed lengths in the even-norm quartic Fibonacci case.
* [checks/fibstatic.py](checks/fibstatic.py) bounds two fixed unequal lengths over Fibonacci by integer intervals and completes the enumeration using relative norms.
* [checks/inventory.py](checks/inventory.py) reconstructs the 131 multiplication tables with [checks/model_rules.py](checks/model_rules.py) and verifies the two introductory tables, including exact dimensions from [checks/table_dimensions.py](checks/table_dimensions.py).
* [checks/fibmoving.py](checks/fibmoving.py) rules out the positive-conjugate case with two moving pairs over Fibonacci using two simultaneous Fourier estimates and integral Gram matrices.
* [checks/fibcross.py](checks/fibcross.py) verifies the linear combinations in [checks/fibcross.json](checks/fibcross.json) for the two signed quotients at opposite places.
* [checks/fibheight.py](checks/fibheight.py) bounds the smaller dimension ratio by testing the residual Gram matrices.
* [checks/fibunits.py](checks/fibunits.py) reconstructs the two quartic signed orbits over Fibonacci and tests the Perron quotients in all thirteen fields.
* [checks/freestatic.py](checks/freestatic.py) checks the conductor and Pell inequalities for the four equal negative codegrees.
* [checks/paulilog.py](checks/paulilog.py) certifies the reduction of the remaining large Pell parameters by enclosing three logarithms.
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
* [checks/cubiccenter.py](checks/cubiccenter.py) recovers dimensions, twists and forgotten images for the positive center of No. 130.
* [checks/cubicdata.py](checks/cubicdata.py) determines the modular matrix and verifies its identities and Verlinde coefficients in the seventh cyclotomic field.
* [checks/cubictails.py](checks/cubictails.py) bounds two cubic orbits using the second indicator and local logarithms.
* [checks/cubicdouble.py](checks/cubicdouble.py) enumerates and tests the five remaining positive double cubic spectra.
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
* [checks/b27.py](checks/b27.py) calls b27.gp to construct the rank-eight ring of multiplicity 27 from the graph. It verifies duality, unitarity, all cyclic decompositions and the entire even tensor.
* [checks/qdata.py](checks/qdata.py) verifies the rank-twenty modular matrices and [A1-centralizer.json](A1-centralizer.json) using qdata.gp.
* [checks/qmodules.py](checks/qmodules.py) computes the possible actions on four pairs for A2 and A3.
* [checks/rotdata.py](checks/rotdata.py) recovers the common rank-36 modular data with rotdata.gp and checks both restriction matrices.
* [checks/sphgold.py](checks/sphgold.py) checks the two ranges of intrinsic dimension in the spherical descent theorem for simple commutative quadratic rings.
* [checks/pueight.py](checks/pueight.py) checks the three moving pairs at discriminant eight, including the dimension plane and cube obstruction.
* [checks/pularge.py](checks/pularge.py) checks the explicit bound on two rational codegrees over the golden field.
* [checks/pumoving.py](checks/pumoving.py) bounds both supplementary pairs over the golden field when exactly two codegrees are rational.
* [checks/pufinal.py](checks/pufinal.py) excludes three moving pairs over the golden field in the spherical problem.
* [checks/puseparated.py](checks/puseparated.py) excludes separated Perron residues at two fours, using the general quadratic dimension lists from [checks/puquadratic.py](checks/puquadratic.py).
* [checks/pucommon.py](checks/pucommon.py) excludes two formal codegrees four with coincident Perron residues in the simple spherical quadratic problem.
* [checks/puhigh.py](checks/puhigh.py) treats four static positions and bounds a symbolic sixth at quadratic field discriminant at least 40, using [checks/pustatic.py](checks/pustatic.py) for the character lattices.
* [checks/pufinite.py](checks/pufinite.py) reconstructs the bounded dimension planes and applies the short character and second indicator tests at discriminant at least 40.
* [checks/pumidmove.py](checks/pumidmove.py) bounds the supplementary pair and tests the remaining spectra with four static lengths at discriminants 13 through 37.
* [checks/pumidsymbol.py](checks/pumidsymbol.py) bounds the last two lengths at discriminants 13 through 37. Its final step uses [checks/pumidproduct.py](checks/pumidproduct.py) for the common divisors of the dimensions.
* [checks/pumidfinite.py](checks/pumidfinite.py) handles the bounded lengths with [checks/pumidrows.py](checks/pumidrows.py). The four tables over the field of discriminant thirteen are reconstructed by [checks/thirteenrows.py](checks/thirteenrows.py).
* [checks/thirteendata.py](checks/thirteendata.py) checks the two modular data of rank 26 and the restrictions for Q2 and Q4.
* [checks/q4.py](checks/q4.py) checks the index 4+sqrt(13) construction by exact path bases on the sixteen positions. It computes the block at a primitive third root with [checks/q4tube.gp](checks/q4tube.gp). It then runs [checks/q2.gp](checks/q2.gp) on the opposite sector, verifies the coproduct and the commutator, and checks the bimodule restrictions.
* [checks/pudozen.py](checks/pudozen.py) tests the four rational codegrees and corresponding character frames at discriminant twelve.
* [checks/pudozenstatic.py](checks/pudozenstatic.py) bounds the last lengths at discriminant twelve and tests the six rational codegrees through the character tables.
* [checks/pusilverstatic.py](checks/pusilverstatic.py) tests the six rational codegrees at discriminant eight with the two exterior labels and the product bound.
* [checks/pusilverlong.py](checks/pusilverlong.py) bounds the fourth static length at discriminant eight by two column tests and a product argument.
* [checks/pusilverbound.py](checks/pusilverbound.py) bounds the second irrational pair at discriminant eight using the local Weyl coefficient at two.
* [checks/pusilverend.py](checks/pusilverend.py) recovers the five character tables at discriminant eight and tests the second indicators.
* [checks/silverpair.py](checks/silverpair.py) checks both even categories at index 4+sqrt(2) with silverpair.gp, using two primes for basis selection.
* [checks/silverthird.py](checks/silverthird.py) checks two coalgebras in the second category using silverthird.gp and finds the possible module and bimodule dimensions.
* [checks/silverfourth.py](checks/silverfourth.py) constructs S4 and checks unitarity, duality and closure with silverfourth.gp over the field generated by sqrt(2), sqrt(7) and i.
* [checks/goldenprefix.py](checks/goldenprefix.py) bounds the fifth length over the golden field with six static positions, using two Fibonacci to Lucas ratios.
* [checks/goldenlast.py](checks/goldenlast.py) bounds the sixth rational codegree over the golden field using integral images of the five other static rows.
* [checks/goldenfinite.py](checks/goldenfinite.py) tests the bounded six rational formal codegrees over the golden field through character inversion.
* [checks/goldenhead.py](checks/goldenhead.py) bounds the third fixed length and the supplementary moving pair in the presence of a large fourth length.
* [checks/goldenframes.py](checks/goldenframes.py) tests three rational lengths and the supplementary pair at discriminant five when the last length is at least one million.
* [checks/goldenproduct.py](checks/goldenproduct.py) bounds the remaining coordinate by products, verifies the trial primes with GP and applies the translated vacuum identity.
* [checks/goldenwindow.py](checks/goldenwindow.py) computes the common list of four lengths at discriminant five when both irrational pairs are large.
* [checks/goldenfivebound.py](checks/goldenfivebound.py) tests the primitive divisor restrictions and the two Fibonacci ratios for the lists with a five.
* [checks/goldenplain.py](checks/goldenplain.py) uses the finite column relations and checks the final projections with no five.
* [checks/goldenranges.py](checks/goldenranges.py) uses the prefix estimates at the two thresholds for the finite calculation.
* [checks/goldenspectrum.py](checks/goldenspectrum.py) verifies the factors of the Fibonacci and Lucas numbers with GP and recovers the possible four-length spectra.
* [checks/goldenend.py](checks/goldenend.py) assembles the two planes and tests the products at discriminant five.
* [checks/threeexact.py](checks/threeexact.py) solves the split and ramified ranges at three in both orders.
* [checks/signedhigh.py](checks/signedhigh.py) tests the two supplementary signed pairs in higher discriminant via the six-row and two moment divisibilities.
* [checks/signedone.py](checks/signedone.py) eliminates the last signed pair outside discriminants 5, 8 and 12 by reciprocal masses, divisibility and indicators.
* [checks/signed12four.py](checks/signed12four.py) excludes four signed pairs at discriminant twelve using the helper signedsmall.py.
* [checks/signed12one.py](checks/signed12one.py) uses signed12join.py and signed12frame.py for the one supplementary signed pair at discriminant twelve.
* [checks/signed12tiny.py](checks/signed12tiny.py) bounds the mass of the signed dimension pair at twelve with two supplementary pairs.
* [checks/signed12middle.py](checks/signed12middle.py) improves the lower bound at twelve by combining two indicator estimates with the scale congruences.
* [checks/signed12direct.py](checks/signed12direct.py) lists the signed spectra at twelve up to the proved scale bound.
* [checks/signed12short.py](checks/signed12short.py) excludes larger scales with a short supplementary pair at twelve.
* [checks/signed12long.py](checks/signed12long.py) excludes larger scales with two long supplementary pairs at twelve.
* [checks/signed12end.py](checks/signed12end.py) uses dyadic blocks and two integral classes to finish discriminant twelve.
* [checks/silverfourlow.py](checks/silverfourlow.py) bounds small signed dimension masses at eight with three supplementary pairs using silverdata.py.
* [checks/silverfourmid.py](checks/silverfourmid.py) checks the remaining interval of small masses with four signed pairs at eight.
* [checks/silverfourlarge.py](checks/silverfourlarge.py) bounds the signed dimension multiplier for four pairs at discriminant eight.
* [checks/silverfourend.py](checks/silverfourend.py) excludes four signed pairs at discriminant eight by comparing both orders and the indicators.
* [checks/silveronelow.py](checks/silveronelow.py) checks the small static lengths and short indices in the one-pair mass bound at eight.
* [checks/silveronelong.py](checks/silveronelong.py) bounds a static codegree with nonrational evaluation in the signed order at eight.
* [checks/silverone.py](checks/silverone.py) rules out one supplementary signed pair at eight, using silveronejoin.py and silveroneframe.py for the character calculations.
* [checks/silvertwotiny.py](checks/silvertwotiny.py) excludes the small mass range with two supplementary signed pairs at eight.
* [checks/silvertwoend.py](checks/silvertwoend.py) treats the two supplementary pairs at eight through multiplier 100000 with silvertwodirect.py, silvertwojoin.py and silvertwoxz.py.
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
* [checks/quarticrecover.py](checks/quarticrecover.py) recovers the dimension frames and tests the symmetric tensors, using quarticlow.py for the rays and the supplementary spectra.
* [checks/quarticthird.py](checks/quarticthird.py) excludes two large supplementary codegrees in the positive quartic case by three rotation estimates.
* [checks/quarticprime.py](checks/quarticprime.py) tests the two places over five and seven and verifies the integral relations for two sevens.
* [checks/quarticfour.py](checks/quarticfour.py) tests the rational supplementary characters with a four using congruences on the trace of the global dimension.
* [checks/quarticconjugate.py](checks/quarticconjugate.py) treats conjugate characters of equal length in the presence of four and checks the local traces at sixteen.
* [checks/quarticdyadic.py](checks/quarticdyadic.py) uses a local column at two to bound the larger quadratic codegree when a rational character has dyadic valuation one.
* [checks/quarticsix.py](checks/quarticsix.py) checks the scalar bounds and remaining lengths after the two local columns at six.
* [checks/quarticrat.py](checks/quarticrat.py) tests the four rational supplementary rows up to the two triples beginning with two eights in Theorem 294.1.
* [checks/quarticeightnine.py](checks/quarticeightnine.py) tests two eights and a nine using the positive form on a sum of two labels and a third label.
* [checks/quarticthreeeight.py](checks/quarticthreeeight.py) checks the three-eights argument with a longer row, including the minimum one-norm for each remaining array.
* [checks/quarticequal.py](checks/quarticequal.py) checks the primitive dyadic trace forms and the possible Fourier modes for four eights.
* [checks/quarticlong.py](checks/quarticlong.py) checks the estimates for orbits of three and four characters with rational codegrees.
* [checks/quartictwopairs.py](checks/quartictwopairs.py) tests two pairs of conjugate rows at rational lengths and the resulting fields at two.
* [checks/quarticonepair.py](checks/quarticonepair.py) checks the rational lengths with one quadratic orbit and the paired trace congruences for two short lists.
* [checks/quarticrationalend.py](checks/quarticrationalend.py) excludes the last rational supplementary lengths by a trace test, three convex hulls, the indicator signs and the two orbit matrices.
* [checks/quarticlarger.py](checks/quarticlarger.py) bounds a quadratic pair next to a four using two rotations and a projection off induction.
* [checks/quarticbigpole.py](checks/quarticbigpole.py) bounds the last rational codegree in the presence of a four by an interval test and local partners.
* [checks/quarticfourbound.py](checks/quarticfourbound.py) reduces the bounded case of a supplementary four and a genuine quadratic pair to eighteen sets of lengths.
* [checks/quarticfifteen.py](checks/quarticfifteen.py) checks the three rational bounds on the simultaneous spectral estimates at conductor fifteen.
* [checks/quarticfortybound.py](checks/quarticfortybound.py) checks the joint spectrum bounds at conductor forty and the estimate on the product of the other three reciprocals.
* [checks/a1.py](checks/a1.py) builds [checks/a1.cc](checks/a1.cc) and tests the quaternion associator from [checks/a1.txt](checks/a1.txt) by integer arithmetic.
* [checks/quartictwogenuine.py](checks/quartictwogenuine.py) bounds both genuine quadratic pairs, using two difference projections on the same spectral type.
* [checks/quarticeightsixteen.py](checks/quarticeightsixteen.py) checks the dyadic Fourier entries against seven inequalities at conductor sixteen.
* [checks/quarticotherorbit.py](checks/quarticotherorbit.py) treats the supplementary orbit of size four with repeated quadratic lengths.
* [checks/a2.py](checks/a2.py) generates and checks the graph intertwiners for No. 125 from a2.cc and a2.txt.
* [checks/a3.py](checks/a3.py) checks the algebra, both cup rotations and the convolution estimate using a3.cc and a3.txt in addition to the inputs for No. 125.
* [checks/quarticsigned.py](checks/quarticsigned.py) excludes a signed matrix block by testing the symmetric functions of four simultaneous induction classes.
* [checks/quarticonegenuine.py](checks/quarticonegenuine.py) bounds both rational formal codegrees when the other two are quadratic conjugates.
* [checks/quarticboth.py](checks/quarticboth.py) excludes two orbits of unequal quadratic lengths by local tests and rotational estimates.
* [checks/quarticsignedgrid.py](checks/quarticsignedgrid.py) bounds the mass for a signed complement with rational lengths or rational evaluations.
* [checks/a4.py](checks/a4.py) certifies No. 131 using [checks/a4.cc](checks/a4.cc) and the integer table [checks/a4.txt](checks/a4.txt) for the near-group category on seven invertibles at level 42.

The replay tests the specified finite calculations. The structural arguments, uses of cited results and conclusions of the manuscript need separate mathematical review.

## Using the catalogue

The original candidates A1, A2, A3 and A4 are now Nos. 94, 125, 128 and 131. Former Nos. 94–123, 124–125 and 126–127 are now Nos. 95–124, 126–127 and 129–130. The realized array of [rank8-rings.json](rank8-rings.json) follows Table 1. The unresolved array is now empty. Table 2 describes the remaining cases for exhaustiveness.

Each grading record gives the components of the universal grading and its group table, both indexed from zero. C2_neutral_ranks lists the neutral rank for each surjection to the group of order two, with repetitions. An empty list means no such grading.

Each N[i][j][k] is the multiplicity of basis element k in i times j, with indices 0 through 7 and unit 0. The array dual is the involution. The lists invertibles and adjoint give basis indices, with the latter closed under products. The integer recognition is the invariant kappa in the introduction. It is injective on this file. An arbitrary ring with the same kappa still requires a based isomorphism check. The value D is the largest real root of dimension_polynomial with coefficients in ascending order. The field scale is an integer satisfying abs(scale - 10^8 D) < 1. The three TeX fields transcribe the dimension, model and source columns, with cross-reference labels from the LaTeX source.

For example, to extract the multiplication matrix of the second basis element in ring 41, run the following from the extracted source folder.

    python3 -c 'import json; r=json.load(open("rank8-rings.json"))["realized"][40]; print(r["key"], r["N"][1])'

The numerical columns are recomputed from the model constructors and compared with the PDF source and with the JSON file. The JSON file is never used to generate the mathematical examples. The master replay includes this comparison. To check only the tables, run

    python3 -B checks/inventory.py

## The center of the ring of multiplicity 27

[B2-center.json](B2-center.json) contains the unique possible positive center data in Sections 138 and 139. Theorem 184.1 constructs the category of No. 130, called B2 in earlier drafts. The algebra of Theorem 138.1 is given by unit induction in its center. The first eight entries of labels specify the induction of the unit. The two plus and minus labels in each pair are dual. Each entry of S56 gives the coefficients of 56 times the normalized modular matrix in the basis of powers 0 through 5 of exp(2 pi i / 7). Each T14 entry is an exponent of exp(2 pi i / 14). The row F[i] gives the multiplicities in the forgotten image in the basis order of No. 130. The multiplication convention for N is the same as in [rank8-rings.json](rank8-rings.json). Run python3 -B [checks/cubicdata.py](checks/cubicdata.py) to reconstruct and compare all these entries.

[A1-centralizer.json](A1-centralizer.json) gives the modular matrices and the fusion rules forced in the rank-twenty problem of Theorem 185.1. The quaternion construction (No. 94, formerly A1) realizes these data and the connected algebra. The convention is described in the file.

[A23-centralizer.json](A23-centralizer.json) gives the common modular data forced by Theorem 187.1. Both restriction matrices are in the corresponding bases of [rank8-rings.json](rank8-rings.json). Nos. 125 and 128 realize both algebra conditions on B in one Morita class. The labels A2 and A3 identify the original candidates.

[Q24-center.json](Q24-center.json) gives the two possibilities of rank 26 with three choices of marked induction, in the notation of Section 207. All give nonnegative integral restriction maps to both Q2 and Q4, realized as Nos. 122 and 126.

Optional comparison with the Anyon Atlas
------------------------------------------

The classification and its main verification need no data from this catalogue. To reproduce just the independent comparison, use [checks/compare_anyon.py](checks/compare_anyon.py) with the command `python3 checks/compare_anyon.py --online` with network access. It requests public bosonic records from anyonatlas.org, checks the November 2026 edition by SHA-256 and compares the exact S and T entries in the two matches. The program also accepts a directory of saved inputs as explained in its docstring. It is deliberately separate from checks/run.py.

[rank26.json](rank26.json) gives the realized L0 datum and both restriction maps with the simultaneous ordering of Theorem 210.1. The common labels in induction are P, Pprime, A, B, H0 and H2. For exact S entries use the coefficients in the indicated basis divided by 468. All exponents are modulo 156.

## Algebra presentations over positive Fibonacci Hecke categories

The file [ade-models.json](ade-models.json) indexes 48 connected separable algebras on 44 underlying objects, with labelled sources. Each record contains an oriented matching graph and an orbit of base points. Each phase exponent in that record specifies one algebra class, using the reference bases of Huixuan He, Morita equivalence for Fibonacci Hecke categories of finite ADE type, Tables 2 and 3. Multiplication is internal composition on the indicated module. Numerical multiplication matrices for the algebras are not part of this file. The based ring of bimodules is given in full in [rank8-rings.json](rank8-rings.json) under the specified number. Running python3 -B [checks/ade.py](checks/ade.py) checks all the return coefficients, recovers each rooted graph from its object, and verifies the counts. The categorical classification of the lifts is an input.
