# New rank-eight fusion categories from new supertransitive subfactors

Sébastien Palcoux

*GPT-6.3 Astra assisted with the research and preparation of this manuscript. Complete human verification is pending.*

[Read the manuscript](Seven_subfactors.pdf) · [LaTeX source](Seven_subfactors.tex) · [Complete archive](Seven_subfactors.zip) · [Figures](figures/) · [Verification](verification/README.md)

Seven irreducible finite-depth inclusions give eight distinct rank-eight Grothendieck rings. Theorem 1.1 gives the seven graph pairs in the order below. Appendix A gives all eight fusion tables, including both orders of multiplication for Q17N. A repeated name identifies equal fusion rules. Tensor equivalence of the two categories need not follow.

| Figure | Index | Principal even part | Dual even part | Odd rank | Supertransitivity |
| --- | --- | --- | --- | ---: | ---: |
| 1 | 8 cos²(π/7) | [B27](figures/b27-principal.pdf) | [B27](figures/b27-dual.pdf) | 6 | 5 |
| 2 | 4 + √13 | [Q16R](figures/q16r-principal.pdf) | [rank twelve](figures/q16r-dual.pdf) | 8 | 4 |
| 3 | 4 + √2 | [S1](figures/s1.pdf) | [S5](figures/s5.pdf) | 6 | 5 |
| 4 | 11 + 6√2 | [S4](figures/s4.pdf) | [S4](figures/s4.pdf) | 8 | 1 |
| 5 | 12 + 3√13 | [rank twelve](figures/q10r-principal.pdf) | [Q10R](figures/q10r-dual.pdf) | 6 | 2 |
| 6 | 19 + 5√13 | [rank twelve](figures/q17n-principal.pdf) | [Q17N](figures/q17n-dual.pdf) | 6 | 2 |
| 7 | 8 + 5√2 | [S5](figures/s3-principal.pdf) | [S3](figures/s3-dual.pdf) | 6 | 2 |

Corollary 9.1 gives two Morita classes of size three among the eight models. One consists of Q16R, Q10R and Q17N, the other of S1, S5 and S3. Proposition 9.2 shows why the class represented by S4 is separate, even though S4 and S5 have the same simple dimensions. The fourth class is represented by B27. These four classes concern the models in this paper.

## Rebuilding and checking

The [computational supplement](verification/README.md) is part of the proof. From this directory, with Python 3.10 or later and PARI/GP installed, run

~~~sh
python3 -B verification/check_exposition.py
python3 -B verification/verify.py
~~~

Run `pdflatex -no-shell-escape Seven_subfactors.tex` until the references are stable, usually three passes. Keep the PDF drawings in [figures](figures/). Each drawing has an editable SVG source. Figure 4 uses a single drawing for both shadings.

The [verification guide](verification/README.md) gives the input data, exact computations and instructions for regenerating all fusion tables without the classification paper. The [transcript](verification/verified-run.txt) and [checks of the printed material](verification/exposition.txt) accompany this copy.

## Acknowledgments

The original path calculations and two of the three algebra constructions appear in Sébastien Palcoux, [*Grothendieck rings of complex fusion categories*, rank 8, v1](https://hexagonmath.org/2612.04377v1). The construction on 1 + U₇ appears in the [joint version with Kai Wang, v3](https://hexagonmath.org/2612.04377v3). The [source credits](verification/README.md#acknowledgments) give section references and links to the original programs.
