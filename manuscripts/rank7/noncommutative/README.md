# Noncommutative Grothendieck rings of complex fusion categories: rank 7

Sébastien Palcoux · Round 10 · 45 pages

The paper classifies the noncommutative Grothendieck rings of complex fusion categories of rank seven, up to based-ring isomorphism. It gives two integral rings, of dimensions 24 and 60, and one nonintegral ring, of Frobenius–Perron dimension $540+240\sqrt{5}$. A finite-depth subfactor of index $(7+3\sqrt{5})/2$ realizes the nonintegral ring in both even parts. The paper computes the rank-29 modular data of the Drinfeld center of every pseudo-unitary categorification of this ring.

[Manuscript PDF](Noncommutative_Rank_7.pdf) · [Single-file TeX](Noncommutative_Rank_7.tex) · [Verification record](certificates/VERIFICATION.md) · [Certificate files](certificates/)

## Compile and verify

Compile from this directory with `tectonic Noncommutative_Rank_7.tex` or `latexmk -pdf Noncommutative_Rank_7.tex`. The TeX file includes the figure, tables and bibliography.

Run the certificate replay from the same directory.

```sh
python3 -m pip install numpy
python3 replay.py
```

The replay uses Python 3.10 or later with assertions enabled. It checks the three fusion tensors, the exceptional character enumeration, the subfactor connection and flat transport, the printed restriction and modular tables, and the orbit sums from Tang's Fourier data. With a C++17 compiler and GMP development libraries installed, `python3 replay.py --raw` also checks flatness in the full path basis.

The optional comparisons against Tang's original PDF and supplemental ZIP are documented with the [modular-data conventions](certificates/MODULAR_DATA.md). The [multiplicity-five census paper](../papers/manuscript.pdf) treats the bounded census of rank-seven fusion rings through multiplicity five.

GPT-6.2 Astra assisted with the research and preparation of the manuscript. Complete human verification is pending.
