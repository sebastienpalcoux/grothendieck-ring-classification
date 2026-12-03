# Geometry/CP audit: original classification lines26786–28078

## Outcome and scope

Read the complete assigned segment, from “Exact reduction of the unitary associator equations” through the four-Kraus cap channel and its critical-rank identities. No substantive mathematical blocker was identified. The main arguments respect the balanced unitary hypothesis and distinguish necessary local constraints from the full categorical construction.

Eight exact source patches are supplied in `geometry_cp_patches.json`. Three make the ambient homogeneous Izumi tensor space explicit in the affine-certificate proposition and averaging argument. Four update obsolete language inherited from the search for a nonexistence obstruction before the complete tensor was constructed. One removes the residual adjective “optional” from the retained reformulation. No theorem, formula, proof step, table, or mathematical counterexample is removed.

The report concerns the immutable source at `merge_round13/source/classification_round12.tex`. No master, assembler, repository, or code file was changed. No mathematical verifier was rerun; the parent reports a fresh successful run of `exact_cp_saturation_operators.py` on all sixteen identities. I inspected the affine verifier and its common coefficient definitions to check the domain of its row witness.

## Exact affine certificate and saturation

The coefficient certificate constructs the mean inside the homogeneous Izumi tensor space. In that space the Q8^4-invariant part has58 real coordinates, of which50 are cap-visible and8 cap-invisible. The displayed39-row witness is an identity on those50 cap-visible coordinates. Averaging therefore proves the functional identity on the **full homogeneous affine solution space**. The original phrase “every tensor satisfying those affine equations” does not state this domain explicitly and could be read as including tensors that do not satisfy the homogeneous linear symmetries. The proposed qualifier closes that scope ambiguity. It does not restrict the saturation theorem beyond its existing hypotheses, since every genuine balanced unitary solution satisfies those linear symmetries.

The verifier explicitly checks that all certificate coefficients and row witnesses are real under the exact conjugation, reconstructs all233 cap equations, verifies Sp(1)^4 invariance, and checks the Gram matrices and the saturation functional. This supports the proof's use of real affine linear algebra rather than merely a complex row-span assertion.

The saturation argument itself is sound: the full Gram identity fixes the total squared cap-column norm; the mean's invariant cap Gram gives the same norm; and the row witness fixes their real inner product. The sum of squared differences is zero in a positive Hilbert space. The positive singular values of the cap compression then force the opposite off-diagonal block to vanish. The small exceptional squared singular value is consistent with d^2=40d+5. Positivity is explicitly limited to the unitary branch.

The text following this theorem still says the remaining Gram and pentagon equations are “to be solved or contradicted” and that the categorification problem is unresolved by the work. The local theorem alone is indeed only a reduction, but the completed manuscript now contains the full construction. The replacement explains both facts directly and points to Theorem`thm:r12-near40-realized`.

## Cubic and quartic targets

The cubic invariant target is a necessary projection of the full pentagon. The quadratic contraction annihilates the raised symmetric-cube blocks, so its value depends only on the certified affine mean. The two displayed descriptions of the radical s agree: sqrt(15−6sqrt5)=sqrt3 tan(pi/5). With u+u^{-1}=−(1+s)/2, the stated positive a=(u−u^{-1})/i satisfies a^2=(3sqrt5−s)/2. The local scalar value alone is correctly not promoted to commutator closure or a unitarizability theorem.

For the quartic projections, the space dimensions36 and28 are the symplectic skew and symmetric matrix summands. The translated Gram defect lies in the scalar symmetric direction; its exceptional squared singular value1−40/d=5/d^2 is positive. The three sector norms and their translation normalization give the stated Walsh combinations. Substituting the printed I0 and I1 into the two equations recovers I2=8+16/d+8/d^2 and I3=−8+128/d−8/d^2. The all-positive sector is exactly90 after cancellation. No unexplained positivity of the twisted crossing is used.

The subsequent twisted-Gram reformulation is consistent. H commutes with the diagonal unitary D, so Q=V*DV is normal; its nonzero spectrum is that of HD. The multiplicities total64, with256 additional zeros. Its Hilbert–Schmidt norm and the positive/negative crossing decomposition give the two printed norms. The negative-crossing counterexample is correctly restricted to the homogeneous linear symmetries and explicitly does not satisfy the Gram or affine cap equations. It remains mathematically useful after categorification is established and is retained.

## Completely positive maps and word bounds

The Kraus family closes under adjoints using the stated conjugation identity, so each Phi_j is Hilbert–Schmidt self-adjoint. Its transpose is the CP map given by the conjugate Kraus family. The constant term in the one-singlet contraction is retained.

The normalization check is particularly useful. Summing the right sides of the singlet identity and using d^2=40d+5 gives the CP map X→Tr(X)I−X/d. The identities U(P_j)=aI−P_{j xor1}, U(I)=−gamma I and gamma^2=1−40/d yield the four rank16 Hilbert–Schmidt projections. The argument that they are not positive maps is valid: a positive map with E(I)=P has every output supported on P, hence range dimension at most4, contradicting rank16. Thus the proof does not confuse orthogonal projections of operator spaces with conditional expectations.

For all-word trace positivity, the scalar matrices have entries between m=3−6/sqrt5 and M=1−1/sqrt5. Their product trace lower bound(4m)^n and the complementary lower bound−60|lambda|^n give the uniform result for n≥4. The six listed word types cover lengths1,2,3 up to permutation and cyclicity. The transposition reversal is handled by quantifying over all words. The cone-closure obstruction also follows: the entrywise lower bound by a positive multiple of the trace survives nonnegative combinations, and a vanishing diagonal coordinate at a limiting coordinate projection forces the whole trace to vanish.

These arguments do not claim existence from CP spectra alone. The full categorical existence proof remains separate.

## Eight-dimensional anisotropy

The preceding-section auditor confirmed the required real form: the pivotal symmetric bilinear form and compatible antiunitary in the unitary branch give real three-planes, and the earlier frame classification identifies the two ordered chiralities. Thus the statement that the real EITFF theorem applies to the eight-dimensional unitary constituent has its required hypothesis.

The operator is a sum of orthogonal projections onto six embedded5-dimensional traceless symmetric-matrix spaces. Its nonzero spectrum has multiplicities8+17+5=30, leaving a6-dimensional kernel. The six original plane projections are independent by their trace Gram matrix, so they exhaust this kernel. Under the uniform mixed traces, the orthogonal projection of Q onto that kernel is(3/8)I, and the squared orthogonal norm is15/8. Multiplication by the least positive eigenvalue3/16 gives45/128.

The rescaling to the original eighteen-dimensional channel projections is also correct: the scalar factor is(16/81)^2, so45/128 becomes10/729, and the compression target becomes2/27. The uniform mixed-trace condition is stated explicitly and is not assumed to follow automatically from the cap equations. The old speculation about obtaining a future contradictory upper bound is removed; the quantitative theorem is retained unchanged.

## Exact local completion and four-Kraus channel

The local completion is explicitly identified as four-point geometry, with the full associator supplied separately. The projection identities for the T_j imply both idempotence and orthogonality of the Q_j by congruence with D^{-1}; the completeness identity gives their sum. The local Gram numbers give a regular simplex in the5-dimensional traceless real symmetric qutrit space. Strict positivity follows from tau^2−6delta=(22sqrt5−49)/81>0, using the correct smallest-eigenvalue estimate for a traceless symmetric3-by-3 matrix.

The displayed Kraus convention gives the claimed off-diagonal formula L_a* V_i* V_j L_b, including its conjugations. The real-symmetric rowspace has dimension6+15·4=66. The text explicitly declines the false additional assertion about annihilating imaginary antisymmetric diagonal blocks. The normalization sum K_m* K_m=2I18 follows from Tr(L_a*L_b)=2delta_ab.

Finally, the critical-rank argument is genuinely algebraic and does not require Q to be Hermitian. Writing Q=YL with LY=I3 makes the two block matrices V and W square12-by-12, with VW=rho. Invertibility of rho gives W rho^{-1}V=I12, hence all sixteen identities and their traces. The stated spectrum of rho=Phi(T0) is positive, has multiplicities summing to12, and has trace6, consistent with the Kraus normalization and Tr(T0)=3.

## Changes intentionally not made

The mathematical negative results about possible proof methods remain relevant and are retained: the crossing is not positive under linear symmetries alone, the E_j are not positive maps, positive CP words cannot isolate a diagonal corner, and the local cap completion is not itself a categorical pentagon solution. The revision removes only obsolete claims that the overall categorification still awaits a solution, not these proved distinctions.
