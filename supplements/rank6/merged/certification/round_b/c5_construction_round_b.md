# C5+40 construction: independent completion audit

Date: 3 December 2026.

## Result and scope

No new mathematical error was found in the C5+40 construction in the recovered
revision 20261203a. This review covers the construction criterion, the exact
coefficient tensor, the support reduction, and the deterministic arithmetic
certificate. It does not independently verify the other rank-six exclusion
arguments or assert uniqueness of the constructed category.

The primary source was inspected directly: M. Izumi, *A Cuntz algebra approach
to the classification of near-group categories*, arXiv:1512.04288v2,
Lemma 7.4 and Theorems 8.6–8.7. Printed pages 54, 66 and 67 were rendered and
visually compared with the manuscript; the visual comparison is necessary
because text extraction can lose conjugation bars and barred indices.

## Mathematical checks

- Manuscript lines 37254–37376 specialize sufficient reconstruction conditions,
  not merely necessary fusion-ring conditions. The bicharacter is symmetric and
  nondegenerate; the operators A(g), C and J satisfy the required unitary,
  antiunitary, projective multiplication and Gauss-sum identities. The
  multiplicity space has dimension 8 = 40/5, and d = 20 + 9 sqrt(5) satisfies
  d squared = 5 + 40d.
- The coefficient equations agree with Izumi's printed (8.15)–(8.24), including
  both Gram identities, both conjugation identities, the four-index involution,
  the conjugated bicharacter in the cubic equation, and the barred index on the
  final epsilon factor. The character condition (8.20) is vacuous for the eight
  trivial characters in this construction.
- The algebra in manuscript lines 37662–37689 is a successive monic quadratic
  algebra with a 64-element rational basis. The argument does not require it to
  be a field. The stated involution fixes the five real generators and negates
  i; it preserves the defining relations and gives ordinary complex conjugation
  at the intended complex point.
- The charge reduction covers the full cubic system. Outside the stated
  conservation law every summand and the constant term vanish separately.
  Inside it, choosing one internal charge determines the other two, so the
  code evaluates all potentially nonzero entries rather than sampling entries.
- The common denominator and coefficient-bound argument is consistent with
  the implementation. A product of at most three tensor basis monomials needs
  at most one h-squared and one x-squared reduction; the additional scalar
  factors introduce no h or x. The stated multiplier therefore clears the
  residual denominators. The weighted norm is submultiplicative by the six
  displayed reduction bounds.
- The modular verifier uses all 64 distinct triangular evaluations at each
  prime. Its prime product exceeds twice the integer coefficient bound. The
  signed 64-bit array operations stay within range for the configured primes:
  operands are reduced before multiplication and the largest matrix dot
  products contain 64 reduced products.

## Fresh executable replay

The checked scripts were read before execution. The following command was run
from the extracted package's parent directory:

```sh
python3 rank6_work/code/c5_40/run_all_checks.py \
  --skip-classification --output audit_new/c5_40_replay
```

All four existence stages passed in approximately 63.7 seconds:

1. Regeneration of all mode positions from the 136 finite representatives.
2. Exact rational reconstruction of the complete tensor, agreeing with every
   stored coefficient and array index.
3. Independent characteristic-zero checking of all linear and Gram identities.
4. Full coefficient-system verification and deterministic CRT lifting.

The fresh result has tensor SHA-256
`4eeaa8521ab19f8d88b4372ab6153272103ea8cba18799a1e508383ec091ac0b`,
598 coefficient vectors and 2,216 nonzero entries. The primes are
4,192,561, 4,192,021 and 4,190,161, each with 64 evaluations. Their product is
73,643,352,360,627,070,741, exceeding
62,353,269,903,237,120,000, twice the certified coefficient-height bound.

The independent classification recount was deliberately omitted from this
driver because it was assigned separately. Its omission does not omit any
existence equation. The fresh logs and machine-readable receipts are in
`c5_40_replay/` alongside this note.

## Editorial consequence

No manuscript or construction-code patch is proposed from this review.
The existence statement can be retained with its current distinction between
existence of a unitary category and classification of all associators. This
review is an independent mathematical and executable audit, not a formal
proof-assistant certification.
