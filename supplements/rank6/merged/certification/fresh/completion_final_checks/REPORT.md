# Final quartic/sextic closure audit

## Result

Independently read frozen classification source lines24625–24964 in full. No mathematical correction was identified. All four requested verifiers passed in fresh Python processes from an isolated temporary copy. The repository inputs were not modified. Logs, commands, timings, source hash, and input hashes are in this directory.

| Script | Scope | Result |
|---|---|---|
| `verify_full_units.py` | Complete unit bases for degrees4 and6 | PASS |
| `verify_unit_tube.py --rank 4 --limit 20` | The manuscript's quartic D≤10^20 window | PASS |
| `verify_quartic_third.py` | All six rational quartic separation intervals | PASS |
| `verify_sextic_third.py` | Two supporting functionals and final bootstrap contradiction | PASS |

The unit-tube arguments are intentional: the script defaults to a much larger height and both field degrees, while the requested proof segment needs precisely the quartic height20 run. No unrequested broader sweep was performed.

## Five-primary complementary rows

The row difference already has support at twists dividing5. Local triviality confines each row to five-primary twists. The sum row has exterior squared mass32 and exterior first twist moment−8. Since every rational mean of a five-primary root is at least−1/4, with equality only at primitive fifth roots, positivity of the squared integral row coefficients forces the sum row's exterior support to order5. Thus both rows have the stated support. On fifth roots the third power is the conjugate of the square; the real modular rows and the known second moments give the two real third moments1/5. The use of positivity here is legitimate in the positive spherical normalization already established for this high-dimensional quartic case.

## Quartic unit sweep

The centered logarithmic cell argument proves generation of the entire unit group modulo sign; it does not assume that the displayed units are fundamental. The inverse logarithmic bound certifies linear independence. Exact trace-ball enumeration gives107 vectors and6 possible unit representatives, with only±1 in the centered cell. The extra sextic basis check gives34977 vectors and70 possible representatives, again only±1.

The actual quartic height20 run reproduces97 logarithmic candidates,23 candidates with integral D, and exactly the two inverse-unit-coefficient survivors printed in the proof:

| Exponents | Ceiling of D | Inverse-unit coefficient |
|---|---:|---:|
| (4,−2,2) | 344 | 6 |
| (7,−3,3) | 4032 | 46 |

Both dimensions lie in the earlier complete window. The loose non-Perron conjugate interval2<D_i<12 is compatible with the stronger reciprocal estimates and the script's root/logarithm enclosures. The height argument introduces no dependence on the later third-moment theorem.

## Quartic third-moment support and cancellation

The two-primary joint scalars are the same layers used in the earlier dyadic Hecke lemma. For the quadratic mode, the three-primary character is trivial. The local projective-line representation splits orthogonally into constants, the nonconstant level-three summand, and higher-level summands. The first two operators have scalars1,−1/3,0, while the third is the identity on the first two and a contraction on the last. This gives the printed convex disks with the stated five-primary signs.

For the faithful mode, the local character at3 has conductor3. The open-coset kernel factors through level3, so the first two moments vanish on higher-level summands and have norm at most1/sqrt3 on the level-three part. Combining with the norm1/sqrt5 at5 gives the first family of disks.

The cancellation of the **real** third coefficient on the level-three part is valid. Let sigma invert the entire three-primary cyclotomic factor and fix the others, including i. Its restriction to the quartic field is g^2. Generalized third rotations have order dividing3, so their real traces are rational. The real third vacuum block is therefore a function of the product of the two Galois labels, and the faithful Fourier coefficient satisfies sigma(C)=−C. The Fourier row itself also changes sign, so its square is fixed. Consequently C is half the difference of the third-moment expression and its sigma-conjugate. On the level-three summand the three-primary part of the cubed twist is the identity, making that difference zero. On the remaining summands its four signed unitary terms have the same dyadic scalar and five-primary norm bound. Orthogonality of the local layers and Cauchy–Schwarz give a total absolute coefficient at most1. This proves the second disk family without an unjustified support assumption on individual central labels.

All six rational separation intervals reproduce exactly the manuscript's lower/upper integer pairs, in units of10^−4:

- 47767 / 47117
- 48250 / 47833
- 48681 / 48413
- 49058 / 48878
- 49379 / 49269
- 49745 / 49644

The interval coverage contains the derived range0.154<W<0.200001. The character-inversion error estimates, third-rotation trace bound, and concavity estimate for the five normalized nonunit dimensions are compatible. The complementary codegree contributions account for the factor28/5 in the row-orthogonality upper bound.

## Sextic third-moment closure

For the field with subfield conductors(5,7), the Frobenius elements at2 and3 agree on the quadratic factor and are inverse on the cubic factor. Thus the relative phases xi and conjugate(xi) in the second and third operators are correct. The character is unramified at3, so the same orthogonal projective-line layers give the first/second common compression and the third contraction. At all remaining primes the lower-left entries1,2,3 are units, and the earlier open-coset norm calculation applies. Because the field lies in Q(zeta35), Galois lifts fixing zeta3 exist; this establishes the third block's product-label dependence without requiring third indicators to be real.

The two supporting functionals pass with exact lower bounds2856553/15000000 and2405627/30000000 (the second after its stated subtraction). The bootstrap d_X>43→d_X>1600→d_X>4300 is numerically conservative. It yields every normalized nonunit square>0.188 and W<0.202. The first concavity estimate then gives T^2/D>4.983. The separate t4−w4 bound and Cauchy–Schwarz give T^2/D<4.978. The margins remain strict after the stated rational rounding and small t0,w0 allowances.

## Artifacts

`SUMMARY.json` records all four successful exit codes, timings, commands, checked counts, and the audited source hash. `INPUT_MANIFEST.json` records the four script hashes. The four `.log` files contain their complete fresh output. There are no proposed mathematical or editorial patches from this segment.
