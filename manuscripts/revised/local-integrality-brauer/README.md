# Local integrality and Brauer theory for modular categories

[Read the paper · 85 pages](Local_Integrality_and_Brauer_Theory.pdf) · [LaTeX source](Local_Integrality_and_Brauer_Theory.tex) · [Computational supplement](#computational-supplement)

*Suggested by Dmitri Nikshych and prompted by Sebastien Palcoux to GPT-6.3 Astra. Human verification is pending.*

The PDF and the self-contained LaTeX file are two forms of the same manuscript. The source includes the bibliography and the vector figure. No external data files are needed to build the paper.

## Reading guide

- Part I (Sections 2–8) proves local integrality, constructs the completed block orders and studies defect, height, Frobenius and factorization. Section 5 relates induction to decomposition numbers, indicators and sphericalization. Proposition 5.19 gives a descent criterion and applies to every fusion category of rank at most three. Section 6 determines the local matrices at half defect in a spherical center and constrains scalar characters of codegree three in either quotient order. Theorem 6.18 determines all possible ranks and dimension lists when three ramifies in the irrational global dimension field under those hypotheses. Lemma 6.19, Theorem 6.20, Corollary 6.21 and Proposition 6.22 give simultaneous estimates on rotations and a direct dimension bound in small rank.
- Part II (Sections 9–13) uses a Tannakian subcategory to define relative defect groups and construct the normalizer correspondence. Section 13 compares the least heights at a prescribed twist in each sector.
- Part III (Sections 14–21) compares the categorical blocks with ordinary blocks, treats twisted group doubles and studies the refined height-zero counting conjecture.

## Building the manuscript

Run the following from the directory containing this file with a current TeX Live installation, including the AMS packages, Palatino and TikZ.

~~~sh
(
  set -eu
  mkdir -p build
  for pass in 1 2 3
  do
    pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error \
      -output-directory=build Local_Integrality_and_Brauer_Theory.tex
  done
)
~~~

The rebuilt PDF is in the build directory.

## Computational supplement

The checks use Python 3.10 or later with assertions enabled and require only the standard library. The following commands write new results in a separate directory and stop at the first difference from the supplied files. Run the commands from the directory containing this README.

~~~sh
(
  set -eu
  cd computations
  mkdir -p recheck
  python3 -B verify.py --output recheck > recheck/checks.txt
  cmp checks.txt recheck/checks.txt
  cmp blocks.json recheck/blocks.json
  cmp matrices.json recheck/matrices.json
  python3 -B check_modular.py > recheck/modular.txt
  cmp modular.txt recheck/modular.txt
  python3 -B check_markings.py > recheck/markings.txt
  cmp markings.txt recheck/markings.txt
  python3 -B check_doubles.py > recheck/doubles.txt
  cmp doubles.txt recheck/doubles.txt
)
~~~

| Program and output | Coverage |
| --- | --- |
| [verify.py](computations/verify.py) · [report](computations/checks.txt) | Ten untwisted doubles, 22 group and prime pairs, 316 blocks, 128 section maps and 56,569 local matrix entries |
| [check_modular.py](computations/check_modular.py) · [report](computations/modular.txt) | SU(2) at levels 1–30, 59 level and prime pairs, 278 blocks and 6,539 basis products |
| [check_markings.py](computations/check_markings.py) · [report](computations/markings.txt) | A product of Ising categories, SU(2) at level 8, 155 orbits under 11 quotient markings and sector and twist comparisons for 316 blocks |
| [check_doubles.py](computations/check_doubles.py) · [report](computations/doubles.txt) | Consistency checks on the saved data for support components, heights, defect groups, masses and twist sets, including the comparison of S4 and D8 at 2 |

### Data for Figure 1

The two matrices in Figure 1 are in [matrices.json](computations/matrices.json) under `S3 → W → 2` and `S3 → W → 3`. Rows and columns follow the order in `S3.labels`. The common denominator for this example is 6.

Label indices in [blocks.json](computations/blocks.json) start at zero. In [matrices.json](computations/matrices.json), each group has a common denominator equal to its order. Each numerator is a vector of coefficients in ascending powers of a primitive root of unity whose order is the group exponent. Divide by the common denominator to recover the matrix entry.

The group-double data cover only the untwisted case. These finite checks leave the general arguments, including those for nontrivial associators, to independent mathematical review.
