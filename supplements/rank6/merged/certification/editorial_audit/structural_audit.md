# Structural and construction audit of the rank-six classification

## Scope and outcome

Source reviewed: `round12/Rank_Six_Fusion_Rings_Round_12.tex`, from the noncommutative classification through the free-involution classification (old lines 242–10334). This includes the noncommutative and integral sectors, cyclic actions, gradings, rank-four subcategories, quadratic-extension finiteness, Ising and cubic extensions, the four-invertible branches, the five-invertible near-group branch and its subsidiary results, product comparisons, corank-one subcategories, and multiplicity bounds. I also independently reviewed the stable-algebra lemma, the Ising bridge and the rank-eight algebra construction (old lines 21695–22000), with their immediate algebra-object prerequisites.

The audit produced **21 exact-string replacements**, saved in `structural_patches.json`. Each `old` string occurs exactly once in the frozen source. The master TeX and repository files were not edited by this agent. The changes include mathematical scope clarifications, one omitted applicability argument, exact reference refinement, two TeX formula corrections, removal of obsolete unresolved-status statements, and three genuine consolidations of repeated material. No remaining fatal gap was identified in this assigned scope after the stated corrections and checks. This is a mathematical audit and targeted certificate replay, not a formal proof verification or a claim that every executable certificate in the project has been rerun.

## Corrections with mathematical content

1. **Quadratic extensions of a rank-four subcategory, `thm:four-two-finite`.** The four-character Galois-orbit normalization uses irreducibility of the quadratic exterior polynomial over the base field. Its conductor argument must explicitly be restricted to `K != F`. Split cases do occur; Fibonacci times Rep(S3) supplies an elementary example. The proof's later S-unit step already includes `K = F` and requires no such normalization. The patch makes the case split explicit without changing the theorem.

2. **Use of Arhancet's noncommutative classification.** A positive spherical structure by itself does not give a unitary structure. The sentence following the citation could be read as importing the unitary ring theorem solely through positivity. The replacement points instead to the manuscript's own dimension-block multiplicity argument, which is valid in the positive spherical setting.

3. **Affine-source obstruction for the dual-pair Klein category.** The proof applies a list of dominant central-source images to one nonpointed affine factor. The missing applicability argument is short: a central simple with pointed forgetful image is invertible by the already proved central-types proposition; a nonpointed factor therefore has an exterior simple in its image; either exterior simple generates the target. Thus the individual central functor is dominant. The patch supplies this argument.

4. **Ising bridge theorem quantifier.** The actual construction chooses a specific unitary half-E6 realization and an explicit algebra in it. Its theorem should assert that there *exists* a unitary realization admitting the algebra, rather than use wording potentially interpreted as a claim about an arbitrary unitary realization. The resulting existence and Morita-equivalence conclusions are unchanged.

5. **Natale citation.** The corank-one argument uses precisely Theorem 6.3 of Natale's paper, which states that every semisimple Hopf algebra of dimension below 36 is group-theoretical. The patch gives the exact theorem number.

## Obsolete statements corrected

The earlier Ising analysis repeatedly described R6_8_1660 as an open table or a remaining arithmetic candidate. The later Ising bridge constructs it. The patches update the sharp-field theorem, its proof, the sector theorem, the rank-bound introduction, and the modular-datum subsection accordingly. The old sentence saying that a category and Lagrangian algebra “still” need to be constructed is replaced by the actual construction and uniqueness references. The modular-data and branching computations remain in full.

The multiplicity-16 half-E6 boundary ring is also already realized. Its introductory status is updated while retaining the boundary reconstruction, atlas limitations and independent relative-indicator checks.

The cubic-extension section formerly said that the nonconstant parameter remains unresolved immediately before proving its exclusion later in the same section. The replacement gives a forward roadmap to the complete theorem.

The six-puncture bookkeeping paragraph formerly stated that it made no assertion about compatible associators; the full paper now provides one. The replacement gives the exact later construction reference while preserving the independent bookkeeping result.

Two formula strings `,qquad` are corrected to `,\qquad`, in the Ising relative-center relation and the cubic relative-center trace formula. Two additional occurrences outside this scope were reported to the parent for correction.

## Safe simplifications

- In the cubic finiteness proof, the positive-character Galois-orbit argument and proof that the global dimension generates the full field duplicate the general quadratic-extension theorem. The replacement cites that theorem's proof after checking its hypotheses via the existing cubic fixed-field theorem. The sharper cubic conductor bounds and all exclusions remain.
- The near-group central-source argument and the dedicated fusion-simplicity subsection both prove that every nonunit simple of the rank-eighteen residual datum generates all simples in its fourth power. The early proof now refers to the dedicated explicit tensor calculation; that calculation and its coefficients remain.
- The complete-positivity subsection repeats the entire rank-twelve multiplication table already given at its Tambara–Yamagami construction. The replacement names that proposition and retains the basis conventions and the entire independent complete-positivity proof.

No independently useful theorem, construction or arithmetic certificate was removed. In particular, the all-power ordinary rotation proof, generalized-rotation positivity and finite integrality checks, cap feasibility, punctured-torus rigidity, braid representations, and structural restrictions on possible parents remain meaningful independent results even after categorical existence is known.

## Main mathematical checks

### Noncommutative, integral and graded sectors

The scalar-character decomposition in rank six, Fibonacci action arguments, rational-character obstruction to centrality, and unit/norm reduction in the Fibonacci dual-pair case were checked. The three invertible cyclic-action branches distinguish positive spherical normalization from categorical unitarity. The integral reduction uses the stated rank and strong Frobenius results, then the finite integral list. The rank-four complement presentation and associator obstruction determine the products without presupposing a grading.

The general quadratic-extension finiteness theorem is self-contained apart from its cited general results. Its split-field S-unit proof does not rely on the conductor normalization. The argument that a nonconstant positive parameter has nonrational square is valid using Perron domination and injectivity of the base dimension character. This section can be moved earlier in the book as proposed.

### Ising extensions

The normal form, asymmetric-parameter obstruction, conductor 16/24/40 separation, equality-case twist restriction, relative-center rank computation and conductor-forty obstruction were checked. The rank-37 versus rank-40 distinction, determinant obstruction and genus-one uniqueness preserve the distinction between modular data and categorical existence. The boundary-lattice argument forces rank six: its four norm-two directions first allow ranks 6, 8 or 10, and the six matrix-block count excludes 8 and 10. It does not assume boundary commutativity in advance.

### Cubic extensions

The split-field d-number exclusion, stable ideal/norm test, five-conductor reduction, third-indicator identity, and relative-center large-height estimate were checked. The proof that the third-indicator automorphism is the inverse-of-three automorphism is consistent with the stated indicator conventions. The general fixed-field theorem and the explicit all-height obstruction have different roles and should both remain.

### Four invertibles

The dual-pair/self-dual distinction, Pell compression, central-type arithmetic, local unipotent compression, Clifford cubic bound, primitive-conductor reduction, Morita NIM-representation arguments and fixed-point cases were reviewed. The exact Klein construction retains its coefficient-category crossings throughout the carrier transport; the pentagons are not inferred from numerical agreement. The base category's full hexagons and pentagons and the six required transported associator blocks passed exact replay.

### Five invertibles and C5+40

The local p-adic row lemma, all-height Pell exclusion, rank-eighteen modular-data rigidity, condensation criterion, Morita restrictions, braid irreducibles and their semisimplicity, central-image classification, and parent obstructions were checked. The trivalent parity argument uses the alternating pivotal pairing rather than an unstated positive Hermitian form. The split dagger double and split-transfer argument explicitly reconstruct the needed linear equations without assuming that a positive spherical category is unitary. The rank obstruction after complexification remains valid.

For punctured tori, the Crawley–Boevey–Shaw reference is used only in its sufficient direction. The manuscript's nondecomposition check supplies the needed strict root condition. The multiplicative Horn argument has an explicit rational gap and a certified approximation smaller than that gap. The Kong–Runkel modular-invariance theorem applies to the stated haploid commutative symmetric Frobenius algebra in the doubled modular category.

The all-power ordinary rotation proof was checked prime by prime, including its exceptional 2-, 3- and 5-adic estimates. Its independent arithmetic conclusion is stronger than a finite empirical indicator run. The generalized-rotation section correctly distinguishes all-power positivity from finite-range integrality, and then points to the categorical construction for existence. The primary-three block calculation is consistent with the exact equivalence in Huang–Liu–Palcoux–Wu Theorem 3.9.

### Corank one and dimension bounds

The square-orbit argument survives Morita transport because indecomposability is preserved as a bimodule, and the conjugate sign forces the orbit count to be a square. The order-20 exclusion correctly uses the cyclic-subgroup divisibility obstruction to a simple twisted group algebra. The theorem about a rank-five subcategory therefore supplies the closure obstruction used in the second-largest-dimension estimates.

The norm bound on a fusion coefficient follows from the weighted Schur test for a fusion matrix and its transpose, with the positive dimension vector. The bounds with square-root and fourth-root refinements have the indicated endpoint inequalities and use the lower-rank classifications only under their stated hypotheses. The finite-window generator arguments handle non-self-dual large labels through the symmetric trilinear matrix, rather than treating their nonsymmetric fusion matrix as symmetric.

The section can be moved early, but it has forward mathematical dependencies on the corank-one theorem, the weakly integral/three-invertible/four-invertible classifications and the five-invertible theorem. The labels should remain explicit. Its internal phrases referring to the preceding proof remain valid if the section is moved intact.

The free-involution proof was checked in both cubic and quadratic degree. The dyadic order argument, signed cubic quotients, four Fourier costs, quadratic discriminant equation, and reconstruction from the orbit quotient were reviewed.

## Independent certificate replays in this audit

All commands below exited with status 0.

| Command (relative to workspace unless noted) | Observed result |
|---|---|
| `python round11/classification/r9_verify_klein_exact_field.py` | All six associator blocks unitary and all six pentagon matrices equal over the exact degree-32 field; six pentagons were explicitly reported. |
| `python round11/classification/r9_verify_klein_base.py` | All 1296 coefficient-category pentagons and both hexagons on every triple verified. |
| `python round11/classification/r9_verify_ising_bridge.py --rank-eight` | Six-summand commutative special algebra in the WZW product certified; degree 128, common denominator 768, conjugate bound 338 and cleared identity bound 166 bits. The two directed defect sums are at most 1 and 2 in units of 10^-12. The incompatible scalar equations for `1+y` were detected. |
| `python verify_cubic_complete.py` (cwd `round11`) | Embedding intervals, four conductor exclusions and relative-center third-indicator inequality verified. Stable-norm test counts: (2,656), (5,656), (13,1284), (17,263), (29,263); no nonconstant survivor. |
| `python verify_ising_all_heights.py` (cwd `round11`) | Charged evaluations exactly (4,0),(6,0). Remaining dimension pairs (44,30),(54,40), with the required field only at (54,40). |
| `python verify_free_involution.py` (cwd `round11`) | Cubic field and four Fourier costs checked; final tensors R6_1_23 and R6_1_24. |

The stable-algebra lemma was also checked as an argument: the normalized contracting operator, associator cocycle identity, coefficient growth, geometric decrease and total 64r correction bound are compatible with the stated numerical thresholds. The algebra remains unital. In the rank-eight application the nonzero unit pairing survives, and the established symmetric Frobenius argument gives separability. The Morita classification then excludes the two rank-six possibilities and identifies R8_3_941. Its new repository status can be `realized_unitary`.

## Provenance of the four additional rank-six realizations

| Ring | Prior rule/status | Construction actually establishing existence |
|---|---|---|
| Dual-pair Klein R'(4), R6_4_155 | Previously existing census fusion tensor; this is a new categorification, not a claim to have discovered the based ring. | `thm:r9-klein-realized`: exact transported associator over the coefficient category, with the exact field and base replays above. |
| Quartic Ising extension, R6_8_1660 | Previously existing census tensor of multiplicity eight. | `thm:r9-ising-bridge` and `thm:r9-half-partner-identification`: the Morita dual of the constructed half-E6 extension at `1+y+rho*y`. |
| Quartic half-E6 extension, multiplicity 16 | Outside the census through multiplicity nine; the boundary reconstruction identifies the rule. | `thm:r9-half-realized`: explicit relative associator. Bischoff's Example 4.11 provides coefficient-category input; it does not by itself construct this rank-six extension. |
| Near-group C5+40, multiplicity 40 | Previously surviving near-group candidate. | `thm:r12-near40-realized`: full exact Izumi reconstruction solution. The structural tests alone are not its existence proof. |

Additional model outside the 61-ring list: **R8_3_941**, the Morita dual of the same half-E6 realization at the separable algebra `1+g*y`, by `thm:r9-rank-eight-realization`. It is in the same Morita class as the two quartic rank-six rings. The associated corollary gives exactly two rank-eight Lagrangian algebra classes in that particular Morita class.

## Primary references checked directly

- Andrew Schopieray, dimension-block paper, arXiv:2609.35287, Lemmas 2.1, 3.1, 4.1 and Theorem 5.1: <https://arxiv.org/html/2609.35287v1>.
- Meng–Yu, arXiv:2608.06064, revised paper: section 2.3 invokes Schopieray's positive Galois normalization; Remark 3.12 extends the relevant indicator bounds. The current section citation should not be changed to the removed v1 Lemma 2.1. Read from the paper PDF mirror <https://borowiecki.dev/pdf/2608.06064> after the official endpoint failed.
- Crawley–Boevey–Shaw, *Multiplicative preprojective algebras, middle convolution and the Deligne–Simpson problem*, Theorem 1.1: <https://arxiv.org/pdf/math/0404186>.
- Kong–Runkel, *Cardy algebras and sewing constraints, I*, Definition 3.1, Remark 3.3 and Theorem 3.4(ii): author's PDF <https://www.math.uni-hamburg.de/home/runkel/PDF/sew1.pdf>.
- Agnihotri–Woodward, *Eigenvalues of products of unitary matrices and quantum Schubert calculus*, Theorem 5.3: <https://webhomes.maths.ed.ac.uk/~v1ranick/papers/agniwood.pdf>.
- Dong–Palcoux–Wang, *Grothendieck rings of near-Tambara–Yamagami fusion categories*, Theorem 1.2: the stated three weakly integral alternatives are exactly its conclusion. Read the paper at <https://borowiecki.dev/pdf/2610.35574> after the official endpoint failed.
- Sonia Natale, *Hopf algebra extensions of group algebras and Tambara–Yamagami categories*, Theorem 6.3: <https://arxiv.org/pdf/0805.3172>.
- Huang–Liu–Palcoux–Wu, *Complete positivity of comultiplication and primary criteria for unitary categorification*, Theorem 3.9: <https://arxiv.org/pdf/2210.00792>.

## Follow-up assigned by the parent

A separate report will audit the introductory historical narrative and replace generic Section 6 census-model citations by exact locations in the frozen prior census manuscript. This report's patch set concerns the structural scope above; it does not claim to have completed that later table audit.
