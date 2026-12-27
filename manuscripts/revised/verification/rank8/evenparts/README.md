# Identifications and the common center

These checks accompany §§184 and 208–210 of [the rank-eight manuscript](https://github.com/sebastienpalcoux/grothendieck-ring-classification/blob/main/manuscripts/revised/rank8.pdf). They use the [subfactor paper](https://github.com/sebastienpalcoux/grothendieck-ring-classification/blob/main/manuscripts/revised/rank8-subfactors/Seven_subfactors.pdf) for the constructions.

## Running the checks

Use a full checkout or the extracted [rank-eight reproduction archive](https://github.com/sebastienpalcoux/grothendieck-ring-classification/blob/main/manuscripts/revised/verification/rank8-reproduction.zip). The archive includes the two LaTeX sources and their two required data files in a local inputs directory. Use Python 3.10 or later. Run these commands in this directory.

```sh
python3 -B match_subfactors.py
python3 -B center_graphs.py
python3 -B run_tube.py
```

* [match_subfactors.py](match_subfactors.py) reads the character displays in [the LaTeX source](https://github.com/sebastienpalcoux/grothendieck-ring-classification/blob/main/manuscripts/revised/rank8.tex) and uses the two-dimensional representation printed after the noncommutative display, with the plus sign on A₁. It reconstructs all products by exact rational linear algebra, checks the determinant residues on the generating words and compares all 4,096 ordered coefficients to [fusion.json](https://github.com/sebastienpalcoux/grothendieck-ring-classification/blob/main/manuscripts/revised/rank8-subfactors/verification/fusion.json). That file can be regenerated from scratch with the [companion driver](https://github.com/sebastienpalcoux/grothendieck-ring-classification/blob/main/manuscripts/revised/rank8-subfactors/verification/verify.py).
* [center_graphs.py](center_graphs.py) reads (4.1) and the incidence words under Figures 5 and 6 from the [companion source](https://github.com/sebastienpalcoux/grothendieck-ring-classification/blob/main/manuscripts/revised/rank8-subfactors/Seven_subfactors.tex). It checks both free Gram matrices, both pairs of internal ends, the quadratic forms and the scalar positions used in the comparison of the three inductions. The six odd objects in each of Figures 5 and 6 are distinct from the eight odd objects on which the two algebras act in Figure 2.
* [run_tube.py](run_tube.py) calls 64-bit PARI/GP 2.17.3 with a 1 GB stack. It loads the [connection](https://github.com/sebastienpalcoux/grothendieck-ring-classification/blob/main/manuscripts/revised/rank8-subfactors/verification/q4.gp) and [tube calculation](q4tube.gp) and repeats the reduction at a second prime. Both ends of a tube path use sector zero. Allow a few minutes.

The [transcript](comparisons.txt) records all three tests. The separate [modular-data verification](../checks/thirteendata.py) checks [rank26.json](../rank26.json). Its output is also in the transcript.

The tube computation adapts the [original program](https://github.com/sebastienpalcoux/grothendieck-ring-classification/blob/59a6ccc7540607e4a13291efadc0bdbf21cf1ea9/manuscripts/revised/verification/rank8/checks/q4tube.gp) accompanying Sébastien Palcoux and Kai Wang, *Grothendieck rings of complex fusion categories: rank 8*, under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The root is now explicit in the path lookup. The check of the tube dimensions includes the two zero-eigenspace cases.
