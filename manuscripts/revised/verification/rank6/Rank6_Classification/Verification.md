# Exact calculations for the rank-six classification

[Guide to the two editions](README.md) · [Run the checks](verify.py) · [Test summary](verification.txt) · [Detailed results](calculations.txt) · [Second implementations](independent/README.md)

The mathematical bounds and completeness arguments are in the paper. References to S. Palcoux, [Local integrality and Brauer theory for modular categories](https://github.com/sebastienpalcoux/grothendieck-ring-classification/blob/main/manuscripts/revised/local-integrality-brauer/Local_Integrality_and_Brauer_Theory.pdf) ([Hexagon](https://hexagonmath.org/2612.06459v2) 2612.06459v2) use the numbering of that version. These programs reproduce the finite steps after those reductions. None is a formal proof assistant. In particular, checking associativity of a multiplication tensor cannot establish the existence of a categorification. The existence proofs use the constructions of §§20–23 and the cited models.

## Reproduce a calculation

Use Python 3.10 or later with assertions enabled, from the directory containing `verify.py`. The main suite uses only the standard library. Nothing is fetched, installed or compiled by this suite. The two separate C++ checks at the end of this guide are optional.

~~~sh
python3 -B -E -S verify.py
python3 -B -E -S verify.py --verbose
python3 -B -E -S verify.py --group classification --jobs 1 --verbose
~~~

The four groups are `classification`, `constructions`, `tables` and `further`. Each test runs in a fresh interpreter. Up to three run concurrently by default, with output in a fixed order. A failed subprocess causes a nonzero exit. The first command reproduces [verification.txt](verification.txt), and the second gives the information in [calculations.txt](calculations.txt). Ordering in intermediate sets or dictionaries can depend on the Python version.

To isolate one test, use its linked Python file below. For the classification searches, supply `rings.json` after the filename except for `descent.py`. For example,

~~~sh
python3 -B -E -S checks/descent.py
python3 -B -E -S checks/quartic.py rings.json
python3 -B -E -S checks/quadratic/static.py rings.json
python3 -B -E -S checks/klein4.py
~~~

## 1. From the bounds to the possible rings

These numbered sections belong to the classification paper. The number of intermediate arrays depends on the parametrization. Only the final comparisons use isomorphism classes. When an obstruction has a name instead of a ring identifier, its mathematical proof is required.

| Section | Entry point | What to compare |
| --- | --- | --- |
| [§7](rank6-core.pdf#page=18) | [descent](checks/descent.py) | `fields` and `count` test 57 quadratic fields. The rows on either side of the trace threshold 5,000 give $(14378,157,1,0)$ and $(448,2,0,0)$. The sole joint case fails the last estimate. No catalogue is read. |
| [§8](rank6-core.pdf#page=22) | [cubic](checks/cubic.py) | `signed`, `double` and `rational` test the shapes and orbits. At conductors 7, 9, 13 and 19 the rational complements with codegrees at least four give 4, 3, 2 and 0 possibilities, respectively. `exactframes` and `tensor` recover two tables at conductor 9 and one at 13. The graded cubic product is accounted for in §6. |
| [§§9–10](rank6-core.pdf#page=28) | [quartic](checks/quartic.py) | For 69 ordinary spectra the descent test gives 470 proposals, eight after projection and two after bounding the other embeddings. Both violate the joint Fourier bound of Lemma 5.1 at conductor 24. There are 72 and 20 fields, 30,716 and 17,975 rays, and four remaining tables in each branch before the last obstruction. The multiplicity-14 table fails the fixed-involution argument. Seven remain. |
| [§12](rank6-core.pdf#page=39) | [sextic](checks/sextic.py) | The conductor test begins with 41 pairs. `enum` uses exact ellipsoid enumeration. A total of 20,571 trace vectors are visited. Only $(5,7)$ and $(13,13)$ yield tables. |
| [§16](rank6-core.pdf#page=51) | [integral](checks/integral.py) | `profiles` and `splits` give rational codegrees and orbit sizes. `reconstruct` recovers integral products. The even commutative rank-six search goes from 1,568 profiles to 41 classes. Four of the final 16 are eliminated by the arguments in the paper. The noncommutative integral case is separate. `corank_one` also checks all nine rank-five tables. |
| [§§19.2–4](rank6-core.pdf#page=65) | [one moving pair](checks/quadratic/static.py) | With all static codegrees at least four, the 4,042 initial choices give 63 progressions, 114 orbit choices, 10,324 arrays, 484 planes, 198 integral arrays and 398 signed choices. Five rings remain after the Gaussian and real Morita exclusions, including the argument for the unbounded Gaussian family. |
| [§19.9](rank6-core.pdf#page=73) | [two moving pairs](checks/quadratic/two.py) | At conductors 5, 8 and 12 the 193 denominator choices give 69 profiles, 2,776 arrays, 185 planes, 103 integral arrays, 344 signed choices and five final possibilities. Three need the dihedral or symmetric-group exclusion. The surviving rings are `3.218` and `6.1712`. |

Scalar codegree three is treated separately in [§19.1](rank6-core.pdf#page=65) and [§19.5](rank6-core.pdf#page=69). The latter determines all products for ring `2.144`, realized by $(G_2)_3$, directly from the dimensions, the character of codegree three and reciprocity.

The quartic test uses [field arithmetic and rays](checks/quartic_fields.py), [signed and ordinary spectra](checks/quartic_spectra.py) and [integral lattice bases](checks/quartic_lattice.py). The large-dimension argument is `large` in the entry point. The sextic [index bounds](checks/sextic_bounds.py) are separate from reconstruction. The quadratic tests in §19 share [arithmetic](checks/quadratic/arith.py) and [rows and recovery](checks/quadratic/rows.py). The [spectral bounds](checks/quadratic/spectra.py) for one moving pair use static codegrees $a\le b\le h\le k$ with $4\le a\le8$, $h\le40$, conductor at most 480 and $k<1600$ after the tail test.

All thresholds in proofs are mathematical bounds, including bounds used to divide an infinite family into a finite initial interval and the remaining cases. The maximum multiplicity 40 is a conclusion. There is no search over all multiplication tensors with coefficients at most 40.

## 2. From the possible rings to tensor categories

[§20](rank6-core.pdf#page=76) identifies the earlier models using the necessary list, their dimensions and the distinguishing fusion rules. The four additional entries use three exact calculations.

### The dual-pair Klein ring in [§21](rank6-core.pdf#page=81)

[`klein4.py`](checks/klein4.py) reads [the six printed matrices](fourcoeff.tex). `verify_base` checks the two hexagons and all 1,296 pentagons of the coefficient category. `explicit_maps` and `verify_pentagon` check unitarity, the duality entry and the reduced pentagon blocks of sizes $9,8,8,8$ and $68,68$. The coefficient lemma explains why these suffice.

### The Morita pair in [§22](rank6-core.pdf#page=84)

[`quartic_construction.py`](checks/quartic_construction.py) reads [the exact coefficient data](checks/quartic_inputs.json). `ambient` verifies the two algebras. `pentagons` checks the two components of the associativity constraint. `morita` checks the algebra calculations for the Ising and rank-eight duals and the obstruction. The [Racah and free-module calculations](checks/quartic_wzw.py) use the [radical arithmetic](checks/quartic_radicals.py). Each radical is checked by its square and sign.

### The near-group rule in [§23](rank6-core.pdf#page=89)

[`izumi.py`](checks/izumi.py) reads the [136 printed seeds](izumi40.tex). `tensor` expands the tensor to 2,216 nonzero entries. `linear` checks the rotation, conjugations, traces and both Gram equations. `cubic` handles all $25\cdot8^6=6,553,600$ equations. Of these, 728,200 have compatible charges. The remaining equations vanish by their supports. The program checks homogeneity, lifts roots modulo $541^{108}$ and compares residues. Here exact vanishing follows from the **norm bound in the paper**. A congruence alone would be insufficient.

## 3. Identifiers, consequences and braidings

- [`catalog.py`](checks/catalog.py) reads [rings.json](rings.json), [Table 1](modeltable.tex) and [the printed products](products.tex). It checks the based-ring identities, conjugations, dimension polynomials, displayed rounding, all 7,320 unit-fixing label orders and all 1,525 ordered nonunit products. It tests the power-sum assertion of [§24](rank6-core.pdf#page=92) on the 58 commutative rings and injectivity of $M_{2,6}$ on all 61.
- [`consequences.py`](checks/consequences.py) checks [§§25–27](rank6-companion.pdf#page=2) and [§52](rank6-companion.pdf#page=96). There are 44 global and 76 simple Frobenius–Perron dimensions, 15 types of proper nontrivial subrings, 19 lattices when ranks are kept and 14 when ranks are forgotten. The 56 irredundant generating pairs occur in 22 rings.
- [`braided.py`](checks/braided.py) implements the necessary tests of [§26](rank6-companion.pdf#page=5). The Vafa equations give 5,725 twist vectors. At the specified splitting primes the two crossing tests leave 567 and then 325. These are **surviving vectors**, not counts of braidings. The transparent subsets are read from twists and product supports. `check_centers` also tests parity. The group arguments, explicit braidings and equivalence statements in the paper turn the upper bounds into the lists of 21, 39 and 47.

For an optional comparison with a separate census in `rank6_models.json` format, run `python3 -B -E -S verify.py --compare PATH`. This compares every full tensor and its identifier, including the order of the basis.

## 4. Further results

These calculations support the full version. They are separate from the construction and classification of the 61 rings.

| Section | Check | Main outputs |
| --- | --- | --- |
| [§§28–30](rank6-companion.pdf#page=11) | [near40](checks/near40.py) | The 18-label modular factor, restrictions and indicators, ordered fixed-space dimensions, three- and five-strand calculations and 34 nonvacuum torus sectors. |
| [§31](rank6-companion.pdf#page=21) | [rot40](checks/rot40.py) | Small-power spectra by rational Galois averaging, including all missing-index counts before the thresholds. |
| [§32](rank6-companion.pdf#page=23) | [charged40](checks/charged40.py) | Trivalent spectra, reversal and multiplicity systems. The ranks modulo 1801 are used as lower bounds. |
| [§33](rank6-companion.pdf#page=28) | [assoc40](checks/assoc40.py) | The rank-47 affine system, its minimum, the five Gram conditions, 100 cubic targets and the quartic tests. |
| [§34](rank6-companion.pdf#page=33) | [auto40](checks/auto40.py) | Partial traces, plane compressions and all 2,280 allowed entries for each lift of inversion and conjugation. These establish properties of the explicit model. |
| [§34](rank6-companion.pdf#page=33) | [fields40](checks/fields40.py) | Four Galois comparisons on 456 positions at each of five indices, and the signs in the semilinear relations. The local and global field arguments follow in the text. |
| [§§35–36](rank6-companion.pdf#page=41) | [frame40](checks/frame40.py) | Latitudes, phases, nonvanishing and both endpoint orientations. The function `endpoint` checks the two distinct real parts in one orientation. |
| [§37](rank6-companion.pdf#page=49) | [cap40](checks/cap40.py) | An explicit local completion, six projections, the 15 off-diagonal spaces and real rank 66. |
| [§38](rank6-companion.pdf#page=52) | [quartic_center](checks/quartic_center.py) | The low rows, rank tests, indicators and identification with [the common modular data](checks/quartic_moddata.json). Both 37- and 40-label intermediate possibilities in the Ising calculation must be treated in the proof. |
| [§§39–41](rank6-companion.pdf#page=58) | [quartic_boundary](checks/quartic_boundary.py) | Conjugates, braid traces, local modules, boundary lattices, block spectra, rank-nine associativity, four defect orbits and the full 37-label modular relation. |
| [§§42–47](rank6-companion.pdf#page=68) | [kmor](checks/kmor.py) | The 26-label Klein datum, 256 compression identities, the two symmetry groups, the split indicators through period 48, possible algebra dimensions and comparison with the [F16-00405 certificate](checks/F16_00405_certificate.json). |
| [§48](rank6-companion.pdf#page=88) | [kbraid](checks/kbraid.py) | The partial traces at labels 2 and 4, the obstruction at 22, traces at 9 and 17, the two projective solutions and the four-strand extensions. |

The rank-40 computation splits into [relative restrictions](checks/quartic_relative.py), [twists](checks/quartic_twists.py) and [modular data](checks/quartic_modular.py). Reduction at 786433 rules out equalities that fail there and proves lower bounds on ranks. The test repeats the coefficient comparison across the allowed frames and embeddings. The manuscript explains the completion from the known rows. The proposed matrices also undergo exact characteristic-zero checks.

## 5. Independent implementations of the largest constructions

The optional [instructions and arithmetic bounds](independent/README.md) describe a second route. These programs read the printed tables and do not call the regular test suite. They construct integers in Python and compile the contraction loops locally. Use Linux with GNU C++17 and the signed-overflow sanitizer.

~~~sh
python3 -EBS independent/c5.py
python3 -EBS independent/klein.py
~~~

- [Near-group calculation](independent/c5.py) and [integer contractions](independent/c5.cpp). The [recorded run](independent/c5-results.txt) works directly in a rational polynomial quotient and verifies all 6,553,600 cubic equations.
- [Klein calculation](independent/klein.py) and [integer contractions](independent/klein.cpp). The [recorded run](independent/klein-results.txt) verifies unitarity of 5,064 associators and checks 43,812,864 scalar entries over all $12^4$ input quadruples.

In both implementations coefficient equality has a stated exact justification. Running more than one implementation guards against coding mistakes. It cannot check whether a category-theoretic hypothesis was omitted from the proof.
