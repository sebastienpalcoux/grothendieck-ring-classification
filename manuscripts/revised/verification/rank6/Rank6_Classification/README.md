# Grothendieck rings of complex fusion categories, rank 6

[Classification, 95 pages](rank6-core.pdf) · [Companion, 100 pages](rank6-companion.pdf) · [Multiplication tables](products.pdf) · [Machine-readable rings](rings.json) · [Exact checks](Verification.md)

Sébastien Palcoux. AI-assisted. Complete human verification is pending.. [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The exact checks cover specific mathematical calculations. The proofs and reductions still require expert review.

## What the classification establishes

The proposed theorem gives sphericality for every complex fusion category of rank six and classifies its Grothendieck ring up to based isomorphism. It gives **61 rings**. Different categories can have the same ring.

| Degree of the global Frobenius–Perron dimension | 1 | 2 | 3 | 4 | 5 | 6 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Rings | 21 | 27 | 4 | 7 | 0 | 2 |

Three rings are noncommutative. Sixty have unitary models. The remaining one, `2.124`, admits no pseudo-unitary model. The near-group rule $C_5+40$ uniquely attains both sharp bounds, multiplicity 40 and Frobenius–Perron dimension $810+360\sqrt5$.

## Reading routes

The classification contains the complete argument for Theorem 1.1 in §§1–24. Its companion contains §§25–53 and links to the results it uses. The classification uses exact computation. A printed list by itself would give no upper bound on the number of rings.

- [Theorem and guide](rank6-core.pdf#page=1) lead to the [61 models](rank6-core.pdf#page=4). Each row gives a single identifying integer for the list, a realization and a reference.
- [§§2–6](rank6-core.pdf#page=6) compare two integral orders from sphericalization. The proof uses central induction, reduction of characters at primes, simultaneous estimates for rotations, and gradings.
- [§§7–12](rank6-core.pdf#page=18) treat sphericality by degree and recover the rings of degrees three through six.
- [§§13–19](rank6-core.pdf#page=44) cover the exceptional spherical characters, noncommutative cases, integral and strictly weakly integral lists, and remaining quadratic cases. [§16](rank6-core.pdf#page=51) includes a short argument for dimension 168 via a more general three-prime proposition.
- [§20](rank6-core.pdf#page=76) identifies the previously known models. [§§21–23](rank6-core.pdf#page=80) construct the Klein dual pair, two Morita-equivalent quartic models, and $C_5+40$. [§24](rank6-core.pdf#page=92) combines necessity and existence.

The companion contains the following results.

- [§§25–27](rank6-companion.pdf#page=2) determine subcategories, generators and braiding possibilities. Exactly 21 rings admit a braided realization. There are 39 pairs of ambient and symmetric-center rings, and 47 possibilities when super parity is distinguished. The counts of 11 modular, 19 nonsymmetrically braided and 8 symmetrically braided rings overlap.
- [§§28–37](rank6-companion.pdf#page=11) study the largest near-group example. [§34](rank6-companion.pdf#page=33) determines the complex-linear and real-linear groups of tensor autoequivalences for the explicit model. Its field of moduli is $\mathbb Q(\sqrt5)$. The model and its Galois conjugates have a form over a number field exactly when the field contains $\mathbb Q(\sqrt5)$ and has no real places. A split form exists exactly when the field contains $\mathbb Q(\zeta_5)$ and every local degree over it above five is even. The minimum degrees are four and eight, respectively.
- [§§38–41](rank6-companion.pdf#page=52) give the common rank-40 center data of the quartic pair, its algebras and Morita results. [§§42–48](rank6-companion.pdf#page=68) treat the Klein case and its braids.
- [§§49–53](rank6-companion.pdf#page=91) return to general results on twist distributions, finiteness at fixed rank, quadratic extensions of orders and stability.

## Inspect a ring

Use Python 3.10 or later. All regular commands use only the standard library, work offline, and require assertions enabled. Run these commands in this directory.

~~~sh
python3 -B -E -S verify.py --ring 4.155
python3 -B -E -S verify.py --moment 4173160260
python3 -B -E -S verify.py --identify input.json
~~~

The third command accepts a nested $6\times6\times6$ array of nonnegative integers, or an object with that array under `N`. Put the unit first. The result gives a basis map, in input order, and the complete products in catalogue labels. The moment command looks up an invariant of a known ring. An arbitrary tensor sharing that integer still requires a comparison of all its coefficients.

- `id` writes the pair $(\mu,j)$ from Table 1 as `mu.j`. Use `16.-` and `40.-` for the two rows outside the earlier range. The JSON order follows these identifiers. The printed lists group the rings by degree and model.
- `N[i][j][k]` is the coefficient of $k$ in the ordered product of $i$ and $j$. Indices 0 through 5 represent `1 A B C X Y` locally to each row. `dual`, `subrings` and `generators` use the same indices. The subrings include the unit subring and the whole ring.
- `dimension_polynomial` has descending coefficients and its largest real root gives $D$. The entries ending in `floor_1e9` are floors after multiplication by $10^9$. `M26` is the unit coefficient of the product of the sum of simple squares with the sum of simple sixth powers.
- `canonical_sha256` hashes the lexicographically least multiplication tensor among all unit-preserving labelings, using one byte per entry, last index fastest. The isomorphism test compares the tensors themselves.

## Verify and rebuild

~~~sh
python3 -B -E -S verify.py
~~~

The [verification guide](Verification.md) links the proof steps to their implementations, [summary](verification.txt) and [detailed output](calculations.txt). Two [independent checks](independent/README.md) of the large constructions are optional and require a C++17 compiler.

Compile [rank6-core.tex](rank6-core.tex), [rank6-companion.tex](rank6-companion.tex) and [products.tex](products.tex) with pdfLaTeX three times each. Keep the fragments together. The classification driver reads [shared.tex](shared.tex). The companion uses a single TeX file. The bibliography is local. No BibTeX or shell escape is needed.

~~~sh
for name in rank6-core rank6-companion products
do
  for pass in 1 2 3
  do
    pdflatex -interaction=nonstopmode -halt-on-error "$name.tex" || exit 1
  done
done
~~~

[SHA256SUMS](SHA256SUMS) applies to the files as distributed, before recompilation.
