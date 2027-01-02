# From the 193-page proof to the 156-page revision

Theorem 1.1 and Corollary 1.2 have the same statements as in [Hexagon 2612.01766v3](https://hexagonmath.org/2612.01766v3). The classification gives 17 integral, five strictly weakly integral and eleven other rings. The numbering, 33 multiplication tensors and sharp bounds remain unchanged. This edition shortens the proof by 37 pages.

## Where the proof changes

| Part | Revised argument |
|---|---|
| §§1–3 | Distinguish the global dimension and simple squared norms from their Frobenius–Perron counterparts. Apply the categorical divisibility theorem in the pseudo-unitary situation, including weak integrality. |
| §§4–6 | Use subcategories, the integral classification results of Alekseyev, Bruns, Dong and Palcoux, and divisibility to restrict dimension lists. The strict weakly integral enumeration uses global divisibility and the lower-rank data. |
| §§8–10 | Combine the two cubic arguments and use a product bound in the quartic case. Lemma 10.9 accounts for both contributions in the faithful Fourier mode. The exact comparisons include the interval domains and the terminal finite search. |
| §11 | Use the independent classification of the three noncommutative rings. The [tensor comparison](checks/models.py) identifies all three. |
| §§12–16 | Bound the quadratic height by divisibility when a fixed and a varying part overlap. Treat the two- and three-pair cases on this plane. Use a signed divisor calculation for the last codegree and check the trace factorizations. |
| §17 | Theorem 17.2 uses the Fibonacci Hecke Morita class for rows 30 and 33. For row 30 it identifies the seven twist-one terms and their formal codegrees before invoking uniqueness. Theorem 17.3 uses the independent pivotal spider construction for row 31. |

The [verification guide](README.md) separates the manuscript calculations, further checks and historical computations. None of the programs assumes the rank-eight classification.

## Citing results across editions

The [concordance](concordance.tsv) indexes 344 distinct LaTeX keys in the two sources. Of the 335 keys in v3, 273 retain their numbers, 28 move and 34 disappear. The revision has nine new keys. A retained key locates a passage. Its statement, hypotheses or proof may have changed.

The [rank-eight paper](https://hexagonmath.org/2612.04377v4) uses the 193-page edition. Continue to cite **v3** for its numbered references, including the following.

- Lemma 2.3, equation (2.7) and its proof give the length, lower bound and parity information used in rank eight. The shorter version retains the discriminant calculation.
- Lemma 6.1 of v3 is the double-coset argument. The revised Lemma 6.1 concerns local divisibility.
- The former §11 gives the detailed noncommutative arguments.
- Lemma 16.7 and equation (16.9) of v3 concern four groups of twists. The revised Proposition 16.7 and equation (16.9) occur in the last-codegree calculation.
- The detailed Hecke actions and the five-vertex star construction remain in v3, §§17.2–17.4. Cite the revised Theorems 17.2–17.3 for the identifications via the companion papers.

The [previous GitHub PDF](https://github.com/sebastienpalcoux/grothendieck-ring-classification/blob/6679ca09c6c6eacda6356a4a9bbb8edab2ca6f32/manuscripts/revised/rank7.pdf), [source](https://github.com/sebastienpalcoux/grothendieck-ring-classification/blob/6679ca09c6c6eacda6356a4a9bbb8edab2ca6f32/manuscripts/revised/rank7.tex) and [verification materials](https://github.com/sebastienpalcoux/grothendieck-ring-classification/tree/6679ca09c6c6eacda6356a4a9bbb8edab2ca6f32/manuscripts/revised/verification/rank7) remain available under their original names.
