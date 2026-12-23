# New rank-eight fusion categories from new supertransitive subfactors

[Read the paper](Four_subfactors.pdf) · [LaTeX source](Four_subfactors.tex) · [Graph drawings](figures/) · [Exact verification](verification/README.md) · [Computation log](verification/verified-run.txt)

Extracted from [hexagon:2612.04377](https://hexagonmath.org/2612.04377) by GPT-6.3 Astra.

Four finite-depth subfactors give at least five pairwise tensor-inequivalent unitary fusion categories of rank eight. Theorem 1.1 lists the inclusions. Figures 1–4 show the principal and dual principal graphs. Appendix A gives the fusion rules. Appendix B compares two other uses of graphs in the classification.

| Figure | Jones index | Rank-eight even parts | Supertransitivity | Exact calculation |
|---|---|---|---:|---|
| 1 | 8 cos²(π/7) | B₂₇ on both sides at the level of fusion rules | 5 | [B₂₇](verification/b27.gp) |
| 2 | 4 + √13 | Q₁₆,R on the principal side, with rank 12 on the dual side | 4 | [Q₁₆,R](verification/q4.gp) |
| 3 | 4 + √2 | S₁ and S₅ | 5 | [The two even parts](verification/silverpair.gp) |
| 4 | 11 + 6√2 | S₄ on both sides at the level of fusion rules | 1 | [Signed cup](verification/silverfourth.gp) |

Equal fusion rules alone do not decide whether two even parts are tensor equivalent.

## Reproduce the proof

The [computational supplement](verification/README.md) is part of the proof. With Python 3.9 or later and PARI/GP installed, run these commands from this folder.

~~~sh
python3 -B verification/check_exposition.py
python3 verification/verify.py
~~~

The [first check](verification/check_exposition.py) reads the LaTeX tables and SVG drawings. The [second check](verification/verify.py) reconstructs the products from both starting sectors and compares them with the [reference tensors](verification/fusion.json). The [recorded run](verification/verified-run.txt) used four parallel jobs.

To rebuild the PDF, run `pdflatex Four_subfactors.tex` three times in this folder. All vector PDFs are included, together with the editable SVG files.

## Relation to the classification

The paper adapts the constructions, coefficient tables and proof text of Sébastien Palcoux and Kai Wang, *Grothendieck rings of complex fusion categories: rank 8*, [v3](https://hexagonmath.org/2612.04377v3), under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). It isolates four existence proofs, explains the subfactor reconstruction and gives compact fusion tables and two-sided checks. The proof is independent of the classification argument. See the [source notes](verification/README.md#sources-and-changes) for the original calculations and changes.
