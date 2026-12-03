# Independent mathematical audit of the C5+40 construction

## Conclusion

I found no remaining missing sufficiency hypothesis, sign or normalization mismatch, characteristic-zero lifting gap, or unitarity gap in the final construction. The categorical existence conclusion follows from the full Izumi reconstruction theorem, provided the explicit finite certificate passes. The parent has freshly replayed that certificate and all five release stages pass.

The four replacements in c5_construction_patches.json make three implicit checks explicit and qualify the closing statement about the earlier cap arguments. They do not change the coefficient tensor, numerical constants, classification count, or proof strategy. Every old string occurs once in the current classification source.

My additional executable check, audit_c5_printed_certificate.py, reads the printed TeX orbit tables independently and compares their 136 representatives with the code. It also recomputes the support counts, scalar identities, coefficient norm, displayed multiplier, height bound, primality, and CRT product. It passes; its machine-readable result is c5_printed_certificate_audit.json. This is distinct from merely rerunning the existing verifier.

## Scope and sources

I read the complete four construction sections beginning at sec:r12-construction-foundation, through the closing classification paragraph, in the frozen round-twelve source (lines 28079–28698). I read all four relevant construction/verification scripts: the orbit constructor, full tensor constructor, linear/Gram verifier, and full CRT verifier.

I checked Izumi's Lemma 7.4, Theorems 8.6–8.7, and the reconstruction statement in Theorem 4.9, using the original paper https://arxiv.org/pdf/1512.04288 and the available local PDF. For the coefficient equations I visually inspected printed page 67; OCR alone is inadequate because it drops conjugation bars and index involutions. The local inspected image is research_theory/izumi-p67.png.

The four code files and coefficient JSON I inspected are byte-identical between the round-twelve resolution package and the current repository's supplements/rank6/merged/code/c5_40/exact_construction/ directory. The tensor SHA-256 is

4eeaa8521ab19f8d88b4372ab6153272103ea8cba18799a1e508383ec091ac0b.

This is the tensor hash in the parent's fresh release summary.

## Reconstruction hypotheses

The required finite abelian group is C5. The positive irrational dimension is d = 20 + 9√5, satisfying d² = 5 + 40d. The multiplicity space K0 has dimension 8 = 40/5. Thus the group order, multiplicity and dimension parameters agree.

The bicharacter β(g,h)=q^(gh) is symmetric and nondegenerate because q is a primitive fifth root. A(g)=q^(2g²)I is a unitary scalar operator, commutes with C, and satisfies the prescribed projective multiplication law. The Gauss sum is −√5 with the chosen positive square root, while C^(−3)=−I. Pairing the basis indices by xor 1 and using opposite signs makes J antiunitary with J²=−I. The equal c-values on paired indices give JC=C*J; evenness of a(g) gives the remaining compatibility with J. All eight characters are trivial, so the character-support equation is vacuous.

The first suggested patch explicitly states nondegeneracy, unitarity, commutation and antiunitarity before the displayed compatibility equations. Those facts are already immediate from the supplied data, but listing them closes the verbal claim that every preliminary hypothesis has been checked.

The source theorem is a reconstruction result, not merely a list of necessary equations: Theorem 8.7 translates the complete coefficient system into the operator system, and Theorem 8.6, through Theorem 4.9, supplies the C* category. There is no unproved step from a braid representation or a numerical associator approximation to a fusion category here. Rigidity and the positive *-structure come from that theorem. The manuscript correctly asserts existence rather than uniqueness.

## Exact coefficient equations

Every displayed specialization agrees with the printed primary-source equation, after renaming the source's internal q index to a and its external x index to z. In particular:

- The Fourier equation has the correct minus sign from ε=−1 and the correct barred multiplicity indices.
- Both trace equations have −δ/d.
- Both Gram equations have normalization 1/5 and the rank-one correction at g=0.
- The two conjugation equations and the four-index bar equation have the correct c-factors and index involutions.
- The cubic equation contains the conjugate of c_t b, the q^(−hk) factor on the right, and the constant involving ε_(bar p). Dropping the bar on p would change its sign; the manuscript and verifier both retain it.

The check_linear implementation flattens row indices (r,t) and column indices (s,u). It checks both Gram sides with the corresponding conjugation, rather than assuming one from the other. The cubic vectorization uses the same six external indices and signs as the manuscript.

## The printed coefficient tensor really specifies the input

The two tables supply 100 representatives for A and 18 for each odd shape. I parsed their TeX directly and matched every representative and exact value identifier to REPRESENTATIVES in the standard-library orbit constructor. This catches a possible failure mode in which the code passes but a printed table contains a transcription error. All 136 entries match.

The propagation rules also match the code:

- The four-index involution uses ε_r ε_s ε_t ε_u c_r conjugate(c_t).
- The conjugate propagation uses ε_s ε_u.
- The odd-shape rotation uses −ε_r ε_t ξ^e conjugate(c_u).

The constructor checks closure, consistency of overlapping paths, disjointness of listed orbits, and compatibility of the remaining zero positions. The mode constructor then uses the same rotation operator, Gaussian matrix, eigenprojectors and odd amplitudes as the printed formula.

The apparent divisions by f_lambda^+(0) are legitimate. Their exact values are (1+1/√5)/3 for the two primitive sixth-root eigenvalues and (1−2/√5)/3 for −1; none vanish. The second suggested patch records this directly. The constructor already uses their exact rational-algebra inverses.

The five prescribed real radicals are well-defined at the intended embedding. For x², its numerator is the sum of 60(√5−2) and √3(3√5−5)√(10+2√5), both positive. The identity ρ²=φ is consistent with the product expression for ρ, and that product is positive.

## Rational algebra and conjugation

The six successive monic quadratic relations define a free rational algebra of dimension 64, with the displayed squarefree monomial basis. No field claim is needed. This is a useful feature: identity checking in that algebra is stronger than identity checking at one complex embedding and does not require an irreducibility calculation.

The relevant conjugation fixes r,s,h,t,x and sends i to −i. Because no real-generator relation involves i, it preserves the defining ideal and is an involution of the algebra. At the intended embedding it is ordinary complex conjugation. Thus every residual, including every conjugated coefficient, is an element of that same rational algebra. The third patch states this point explicitly.

The CRT code implements this involution by negating precisely basis coordinates with the i bit set. It does not make an unsupported positivity claim at the other algebra embeddings.

## Denominators and coefficient bound

The weighted coefficient norm is submultiplicative because every reduction relation has norm at most the square of its generator's weight. In particular the potentially delicate norms are 1/3 for h² and 103/120 for x². Reduction of higher monomials cannot increase the multiplicative upper bound.

The rational coefficient file independently gives denominator 480 and maximal weighted norm 303/8. The norm of q^j is at most 3; the c-factors have norm 3/2; the norm of 1/(d√5) is 21/5.

In a product of at most three tensor basis monomials, h² and x² each need reducing at most once. Their denominators are 15 and 480. The additional c-factors and q-powers introduce only the small denominators stated in the manuscript. The common multiplier

T = 57,600 × 480³ = 6,370,099,200,000

therefore clears all residual coefficients, including the linear equations and both Gram equations. Additional reductions in r,s,i,t are integral.

Charge conservation bounds the cubic left-hand sum by forty nonzero products and the right-hand sum by one. Submultiplicativity then gives the stated integer bound

H = 31,176,634,951,618,560,000.

I recomputed it exactly with rational arithmetic, not at a numerical embedding. It also dominates the explicit bounds for the linear and Gram equations.

## Full coverage of the cubic system

The eight charges are exactly the nonzero elements of F3². There are eight ordered pairs of sum zero and seven of each nonzero sum, giving 456 conserving quadruples. Three-term sums occur 56 times at zero and 57 times at each nonzero charge. Therefore there are

56² + 8 × 57² = 29,128

conserving external six-tuples. For each of the 25 group pairs, the verifier evaluates those 29,128 entries, or 728,200 entries per algebra evaluation.

This does cover all 6,553,600 cubic entries: outside that charge condition, every individual summand and the constant term vanish identically. For a conserving tuple, fixing the first internal charge determines the other two; a zero charge contributes no term because the index set contains only nonzero charges. The right-hand internal index is likewise unique when present. These are support identities, not numerical sparsity assumptions.

## Deterministic lifting and machine arithmetic

All three integers used in the certificate are prime. At each prime, the verifier demands two distinct roots at every quadratic step and enumerates all 64 evaluations. The successive two-by-two evaluation maps are invertible, so vanishing at those 64 points means every reduced basis coefficient vanishes modulo that prime.

The checked prime product is

73,643,352,360,627,070,741,

which exceeds 2H. Since T times each rational residual has integer coefficients bounded in absolute value by H, divisibility by this product forces every coefficient to vanish in characteristic zero. There is no probabilistic prime or embedding selection argument.

The use of signed 64-bit NumPy arithmetic is safe for this fixed input and prime range. Values are reduced before each product; individual modular products are below 2^44. The largest unreduced dot products have 64 terms and remain below 2^50. Cubic terms are reduced between multiplications and accumulated over at most forty contributions. The large clearing multiplier and height bound themselves are computed with Python integers/Fraction, not signed 64-bit arrays.

## Fresh release evidence and classification consequences

The parent's release_core_fresh/c5_40/SUMMARY.json reports all five stages passing: mode regeneration, rational tensor construction, independent linear/Gram verification, complete CRT verification, and the affected classification recount. Its coefficient hash matches the file inspected here.

The recount reports 61 rings, 27 quadratic dimension fields, ten √5-field cases, and C5+40 as the unique maximizer of both multiplicity and global Frobenius–Perron dimension. Those statements are consistent with the final construction and closing classification paragraph. The count computation verifies consequences of the supplied tensors; it does not replace the inherited exclusion arguments.

The fourth patch preserves the branch hypotheses of the earlier frame/cap results in the concluding prose. Some of those arguments concern the balanced unitary branch, so the broad phrase “necessary restrictions on realizations” should not suggest unrestricted necessity for all complex associators. This qualification does not weaken the new unitary existence theorem.

## Limits of the conclusion

This was a mathematical and implementation audit with an independent printed-data comparison, in addition to the parent's full exact replay. It is not a machine-checked formal proof in a proof assistant and does not classify all associators. Within that scope, I found no remaining obstruction to the stated categorical realization of C5+40.
