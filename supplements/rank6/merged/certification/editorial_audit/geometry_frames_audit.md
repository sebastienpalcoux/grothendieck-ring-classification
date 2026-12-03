# Independent local-frame and mixed-cap audit

## Scope and result

Read the complete first half of the retained geometry chapter, original classification lines24965–26785: the algebraic channel-frame theorem; the complex and real six-plane classification; the global tensor-stabilizer and solvability arguments; five charged frames and their common partition; the unitary mixed-cap endpoint reduction; and the real qutrit simplex and25-dimensional single-projection family.

No substantive mathematical blocker was found in this segment. Two small exact replacements in `geometry_frames_patches.json` clarify the bilinear trace pairing and identify the antiunitary supplying the real form. Neither changes a mathematical statement or discards an independent result. I did not rerun broad verifiers: this pass checks the arguments and their precise hypotheses, complementing the parent's fresh computational gates.

The succeeding geometry/CP material, original lines26786–28078, was independently read by the sphericality auditor. Its report and eight proposed replacements are `geometry_cp_report.md` and `geometry_cp_patches.json`. I reviewed those replacements: they correctly qualify the homogeneous Izumi tensor-space domain of the affine witness and remove obsolete unresolved-problem language, while retaining the local/categorical distinction and all substantive results.

## Algebraic four-strand frames

The forbidden-channel proof uses the full-rank pivotal cap pairing and an identity between morphisms. It does not replace a zero morphism by a vanishing Hermitian norm. The polynomial for each diagonal compression has three distinct rational roots, so its trace is rational even without unitarity. The rational rank-four partial-trace system, despite rank three over the cyclotomic field, is therefore being applied to the correct domain. The multiplicity equations force the printed scalar compressions: rank two and trace4/3 force the eigenvalue2/3 twice; rank three and trace4/3 force4/9 three times. The off-diagonal equation gives the stated isoclinic constants and their complementary values.

The pivotal form supplies symplectic self-adjointness for the four-dimensional complements in the B and E outputs. The six traceless projections have the claimed trace Gram matrix, hence span the five-dimensional symplectic-self-adjoint space. The use of the exceptional map Sp(4,C)→SO(5,C) concerns this local configuration only; an odd relabelling handles the other determinant component. It is not asserted to provide tensor autoequivalences.

For the V output, positivity is used precisely when passing to a real orthogonal frame. The symmetric pivotal form is compatible, in a unitary realization, with an antiunitary whose square is+1. Its fixed real space supplies the eight-dimensional real form required by the later anisotropy theorem. The proposed sentence makes that antiunitary explicit. A positive complex realization alone supplies only the complex bilinear configuration, as the manuscript correctly states.

## The two ordered six-plane classes

The complex theorem assumes tightness; the real theorem derives it by equality in the eigenvalue Cauchy–Schwarz inequality. This distinction is necessary and is made explicitly. I checked the three-plane Gram determinant, its characteristic polynomial, and the complementary-triple argument forcing improper holonomy. The improper triangle has the stated trace3/8. Passing to the ten-dimensional Naimark complement produces the stated quaternion scalar part, and the four edge axes form a regular tetrahedron.

The common-sign condition in the edge formula and the triangle scalar part discard the wrong sign. The two oriented tetrahedra give the two ordered classes. Common orthogonal conjugation acts on axial vectors through a proper rotation and therefore does not identify those chiralities. The resulting nontrivial action of S6 on two classes has kernel A6, so the parity assertion is justified. None of this determines the relative location of two independently occurring cubic families; the text expressly preserves that distinction.

## Associator stabilizers and tensor automorphisms

The stabilizer proof uses the complete associator and unit maps, rather than only the local frame. Its scalar gauge kernel is central. Finiteness of the tensor-autoequivalence group implies finiteness of the stabilizer modulo its center; the invoked Schur argument then gives the required finite commutator group. A terminal nontrivial derived subgroup is perfect when the quotient is nonsolvable.

I checked the Goursat step for perfect subdirect products of SL(2,5). The central A5 fibre product is isomorphic to SL(2,5)×C2 after lifting the A5 automorphism, and hence is not perfect. Surjections from a product of perfect simple-central factors to A5 or SL(2,5) factor through one nontrivial factor. These observations justify the diagonal binary-icosahedral subgroup used in the invariant argument.

The balanced centralizer is a product of four complex symplectic two-dimensional groups; its derivation uses the split pivotal structure and does not quietly assume a positive Hermitian form. Perfect groups act trivially on the one-dimensional fusion spaces. The unique pivotal structure and the unique central object with the relevant underlying object and twist force the action to commute with the joint labels. The invariant counts in tensor degrees at most four agree with those for the corresponding connected symplectic groups. Every associator block contains at most four copies of the higher-multiplicity space, so the larger connected group fixes the entire associator. Its image modulo the scalar kernel is infinite, contradicting the already cited finiteness theorem. This is a global argument and does not improperly promote local frame symmetry.

The extension from the positive complex normalization to all complex categorifications uses the cited Galois transport of the two-Frobenius–Perron-dimension category. The transport of associators, gauge transformations and their inverses preserves the tensor-autoequivalence group. No positivity is inferred for an arbitrary embedding.

## Charged pencil and common partition

The explicit five-charge model is presented only as local common-frame geometry. The claim that it solves every mixed cap equation or gives a full category is expressly excluded. Its projector formulas have the required diagonal and off-diagonal compressions for every permitted phase.

The shared-partition argument is conditional on the specified charged pencil and fine idempotents. It does not establish that every complex categorification has that pencil. On each rank-four image, the six compressed rank-two idempotents yield the Clifford relations with the bilinear trace Gram matrix. Calling this a Hilbert–Schmidt Gram matrix could suggest conjugate transposes and positivity; the proposed replacement removes that ambiguity.

The invertible intertwiner has exactly two distinct nonzero eigenvalues. The scalar and vector coefficients of the inverse-compression identity force each to have multiplicity three. A nontrivial shared partition preserves the rank-eight support and its four-dimensional kernel. Since each fine rank-two block injects into that kernel, two genuinely different balanced partitions would supply four distinct joint cells of dimension at least two, a contradiction. This dimension argument is algebraic, including for non-Hermitian idempotents.

The exact scalar comparison excludes the wrong relative sign. In the compatible complex branch the remaining off-diagonal matrix may be nonzero nilpotent. The manuscript correctly retains that possibility. It removes it only under unitarity, when the matrix is Hermitian. Thus the subsequent endpoint classification does not get applied to all complex categorifications.

## Mixed caps and endpoint reduction

The mixed-cap subsection explicitly assumes the balanced unitary branch. The seven-variable linear system has six independent rows and the stated affine line of trace data. The common fine-frame classification uses a quaternionic3-by-3 Hadamard matrix; dephasing and orthogonality force the Fourier form. The two possibilities for the relative quaternionic two-planes give the displayed two branches.

The signed double-trace constraints separate the two endpoint angles. The charge-pair off-diagonal magnitude is strictly positive. The two quaternionic branches give the sum-of-squared-projections identity needed to force each angle to an endpoint. The one-parameter mixed-cap equation then compares two different slopes and forces uniform mixed traces. This is a necessary endpoint reduction; surviving relative endpoint choices are not asserted to have been exhaustively classified. The statement that this exhaustive relative classification is not certified remains accurate even after one full global tensor has been constructed, so it should be retained.

## Qutrit simplex and the25-dimensional family

The qutrit construction explicitly uses the real form furnished above. I checked the trace, sum and Gram constants for the compressed3-by-3 operators. Their centered forms make a regular simplex in the five-dimensional real traceless symmetric space. The strict positive-definiteness estimate uses the correct extremal eigenvalue bound for traceless symmetric3-by-3 matrices, with tau squared minus six delta=(22sqrt5−49)/81>0.

The normalized D-conjugated operators are rank-three projections with the printed isoclinic constant and sum. For one such projection, the reverse caps give fixed diagonal/off-diagonal Frobenius norms. Writing the six diagonal factors as positive3-by-3 matrices produces a regular simplex with radius parameter eta=(135−35sqrt5)/1452, which is strictly less than1/24. Therefore every orthogonal orientation of that simplex keeps the factors positive definite.

The parameter count is10 for O(5), plus18 for six O(3) block factors, minus3 for the common right O(3) action, giving25. This quotient action is free because the stacked frame has full column rank. These statements classify only the one-projection necessary-condition family. The manuscript correctly says that the other five projections, their joint cap equations and the associator still impose further conditions. The later exact construction supplies existence independently and does not turn this25-dimensional local family into a classification of fusion categories.

## Retention decisions

No independent theorem in the audited segment is made obsolete by the eventual C5+40 construction. In particular the complex-versus-unitary distinctions, local frame classification, solvability theorem, common-partition obstruction, endpoint constraints and qutrit projection family remain meaningful restrictions or classifications of auxiliary geometry. Their scope should remain visible. Only obsolete statements that the overall existence problem is still unresolved should be replaced, as in the companion CP patches.
