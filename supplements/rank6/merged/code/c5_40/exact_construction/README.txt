Exact construction of C5+40
===========================

This folder specifies one exact unitary near-group fusion category with
fusion rules

  g^5 = 1,
  gx = xg = x,
  x^2 = 1 + g + g^2 + g^3 + g^4 + 40x.

Its noninvertible simple object has Frobenius--Perron dimension
20 + 9 sqrt(5), and the global dimension is 810 + 360 sqrt(5).

The construction uses the sufficient coefficient equations in Izumi's
Theorems 8.6--8.7. The accompanying mathematical supplement checks the
preliminary scalar and antiunitary hypotheses. The programs here define
the full coefficient tensor and verify every required equation exactly.
This establishes existence; it does not classify all associators on the
same based ring.


Quick verification
------------------
Run these commands from this folder:

  python exact_izumi_orbits.py --compare-g0 exact_izumi_g0.json --compare-modes exact_izumi_mode_indices.json

  python verify_exact_izumi_linear_gram.py exact_izumi_tensor.json

  python verify_exact_izumi_crt.py --tensor exact_izumi_tensor.json

The first command regenerates the three finite mode tables from the 136
orbit representatives printed in the supplement and compares them with
the supplied mode data. The second independently verifies all linear
relations and both Gram identities using arbitrary-precision integers.
The third verifies the entire system, including the full cubic equation,
using deterministic modular arithmetic and a proven coefficient bound.

Use Python 3.10 or later. The orbit program and independent linear/Gram
checker require only the Python standard library. The tensor constructor
and full CRT checker also require NumPy. No network access, numerical
optimizer, symbolic algebra package, or discovery checkpoint is needed.

The complete CRT check took approximately 71 seconds in the development
environment. It writes verify_exact_izumi_crt.json beside the script.
To preserve an existing report, provide a different output path:

  python verify_exact_izumi_crt.py --tensor exact_izumi_tensor.json --output independent_crt_report.json


Files and their roles
---------------------
exact_izumi_orbits.py
  Contains the 100 zero-group representatives and the 18 representatives
  for each of the two odd mode tensors. Exact propagation rules define
  every position, including all zeros, and are checked for consistency.

exact_izumi_g0.json
  Exact values and positions of the zero-group tensor. This file is
  regenerated from the orbit representatives; it is not a numerical fit.

exact_izumi_mode_indices.json
  Exact dictionary indices for the two odd mode tensors. It is likewise
  regenerated from the orbit representatives.

exact_izumi_tensor.py
  Applies the displayed Gaussian mode formula using rational arithmetic
  and the six quadratic relations below. It expands the three mode tables
  into the complete tensor. The portable version performs exact rational
  operations only and writes the exact JSON construction.

exact_izumi_tensor.json
  The expanded exact tensor: 598 coefficient vectors and an integer index
  array of shape (5,8,8,8,8). There are 2216 nonzero entries among its
  20,480 positions. Every coefficient has denominator dividing 480.

verify_exact_izumi_linear_gram.py
  Independent verification of equations (8.15)--(8.23), including both
  64-by-64 Gram identities at each of the five group elements. It uses
  arbitrary-precision integer normal forms, without modular arithmetic
  or floating-point tolerances. Equation (8.20) is vacuous because the
  eight characters in this construction are trivial.

verify_exact_izumi_crt.py
  Complete verification of equations (8.15)--(8.24). It checks the exact
  charge support, all 64 finite-field evaluations at each selected prime,
  and the explicit bound needed to lift the modular identities to
  characteristic zero. All arithmetic is exact, using rational
  coefficients and integer modular calculations.


Rebuilding the expanded tensor
-----------------------------
To regenerate the data without changing the supplied certified files,
copy exact_izumi_orbits.py and exact_izumi_tensor.py into a new, empty
working folder. From that folder run:

  python exact_izumi_orbits.py --export .
  python exact_izumi_tensor.py

The first command creates the two exact mode-data JSON files. The second
creates the expanded exact_izumi_tensor.json. Its values and indices are
identical to those in the supplied coefficient file. Descriptive metadata
can differ between a regenerated file and the frozen discovery export;
the canonical coefficient-payload checksum below avoids this distinction.

The regenerated tensor can be passed to either verifier by its file path.
The construction and the verification are separate procedures: neither
verifier assumes that the constructor or the orbit propagation is correct.


Exact coefficient algebra
-------------------------
The basis monomial with index a+2b+4c+8d+16e+32f is

  r^a s^b h^c i^d t^e x^f,

where each exponent is 0 or 1. The defining relations are

  r^2 = 5,
  s^2 = 3,
  h^2 = (r-2)/15,
  i^2 = -1,
  t^2 = 10+2r,
  x^2 = (-120+60r+s(3r-5)t)/480.

These monic triangular relations give a rational algebra with a basis
of size 64. The proof does not require an irreducibility assertion.
At the specified complex embedding, r,s,h,t,x are positive and i has
positive imaginary part. Complex conjugation changes only the sign of i.
Here x is an auxiliary scalar generator, distinct from the simple object
called x in the fusion rules.

The group root and the two c-values are

  q = (r-1+i*t)/4,
  c = (1+i*s)/2 or (1-i*s)/2.

Thus q is exp(2*pi*i/5) at the specified embedding.


Why the finite verification is an exact proof
--------------------------------------------
The eight multiplicity basis vectors have charges

  (1,0), (2,0), (0,1), (0,2), (2,2), (1,1), (1,2), (2,1)

in F3^2. The exact tensor vanishes unless

  charge(r) + charge(s) = charge(t) + charge(u).

These are charges of multiplicity basis vectors, not a replacement for
the invertible-object group C5. The verifier checks this support directly
from the exact coefficient file before using it.

For the cubic equation, the external charges force the remaining two
internal indices once one internal index is chosen. Hence each cubic
side has at most 5*8 = 40 nonzero summands, and its quadratic side has at
most one. All 6,553,600 cubic entries are covered at each finite-field
evaluation: 728,200 are evaluated directly, and 5,825,400 vanish
identically by the verified charge condition.

Let Db=480 be the common coefficient denominator. A product of at most
three tensor basis monomials needs at most one h^2 reduction and one x^2
reduction, introducing denominators 15 and 480. Multiplication by c or
its conjugate adds only i and s, with coefficient denominator 2.
Multiplication by q^j adds only r,i,t, with denominator dividing 8.
Neither introduces another h or x. All reductions involving r,s,i,t
have integer coefficients. Consequently the following denominators
suffice:

  Cubic side:       4 * 15 * 480 * Db^3 = 28800 * Db^3
  Quadratic side:   8 * 15 * 480 * Db^2 = 57600 * Db^2
  Cubic constant:   10
  Fourier equation: 40 * Db and 16 * Db
  Trace equations:  Db and 5
  Gram products:    7200 * Db^2
  Other symmetries: 8 * Db, 32 * Db, and 4 * Db

All divide

  T = 57600 * Db^3 = 6,370,099,200,000.

Assign the generator weights (r,s,h,i,t,x) = (3,2,1,1,4,1) and take
the weighted l1 norm of the rational coefficient vector. Each quadratic
reduction has norm at most the square of its generator weight, so this
norm is submultiplicative. The tensor data and scalar formulas give

  max tensor-value norm = 303/8,
  max c-value norm      = 3/2,
  max q-power norm      = 3,
  norm of 1/(d*sqrt(5)) = 21/5.

Each integer coefficient of a residual multiplied by T therefore has
absolute value at most

  H = T * [40*(9/4)*(303/8)^3 + 3*(303/8)^2 + 63/10]
    = 31,176,634,951,618,560,000.

The bounds for the linear and Gram equations are smaller. The verifier
finds both nonzero roots at every quadratic step modulo each prime and
checks all 64 resulting evaluation tuples. Successive two-root
interpolation is invertible, so zero at all 64 evaluations means that
every residual coefficient is zero modulo that prime.

The successful run used

  4,192,561; 4,192,021; 4,190,161.

All equations passed at all 64 evaluations for every prime. Their product
is

  73,643,352,360,627,070,741

which is greater than

  2H = 62,353,269,903,237,120,000.

Each cleared residual coefficient is therefore an integer of absolute
value at most H divisible by this product. It must be zero. This proves
every coefficient identity in characteristic zero, rather than testing
one numerical embedding or using a probabilistic modular sample.


Integer overflow audit
----------------------
The complete verifier uses signed 64-bit arrays and primes below 2^22.
Every factor is reduced before multiplication, so products are below
2^44. The longest matrix inner product contains 64 such terms and is
below 2^50. Fourier sums contain five terms, trace sums contain eight,
and cubic accumulation contains at most 40 reduced terms. All these
are safely below the signed 64-bit limit. Prime generation, root finding,
denominator calculations, coefficient bounds and CRT products use Python
arbitrary-precision integer and rational arithmetic. No floating-point
arithmetic is used by the complete verifier.


Frozen data identifiers
-----------------------
Full coefficient-file SHA256:

  4eeaa8521ab19f8d88b4372ab6153272103ea8cba18799a1e508383ec091ac0b

Canonical values-and-indices payload SHA256:

  579d5a881fed407899107896df55bfd637222f2c79493702d549bce934c25bc6

The canonical checksum hashes a JSON object containing only "values" and
"indices", serialized with sort_keys=True and separators=(',', ':').
It is unchanged if descriptive metadata is reformatted. The supplied
orbit tables and exact constructor independently reproduce this payload.


Mathematical source
-------------------
M. Izumi, A Cuntz algebra approach to the classification of near-group
categories, Proc. Centre Math. Appl. Austral. Nat. Univ. 46 (2017),
222--343; especially Lemma 7.4 and Theorems 8.6--8.7.
Preprint: https://arxiv.org/abs/1512.04288v2

The accompanying resolution supplies the scalar specialization, full
coefficient formula, all 136 orbit representatives, and the mathematical
proof of the exact verification criterion.
