# Rank eight · correction to Hexagon v3

The [classification by Sébastien Palcoux and Kai Wang](../manuscripts/revised/rank8.pdf) gives **134 rings**, including 99 commutative and 35 noncommutative rings. The extra ring has maximum multiplicity five. Its [fusion rules](https://sebastienpalcoux.github.io/grothendieck-ring-classification/?ring=Rank8-H40) are outside the census through multiplicity three. All 133 tensors from [v3](https://hexagonmath.org/2612.04377v3) retain the same coefficients in the same bases.

## Finding an entry in Table 1

| Hexagon v3 | Current row | Model |
|---:|---:|---|
| 1–102 | 1–102 | Unchanged numbering |
| — | [103](../manuscripts/revised/verification/rank8/models.tex#L103) | [Fibonacci and semion](https://sebastienpalcoux.github.io/grothendieck-ring-classification/constructions.html#Rank8-H40) |
| 103–133 | 104–134 | Add one to the v3 number |

The [proof index](../manuscripts/revised/verification/rank8/PROOFS.md) gives the old and new number, identification and construction for every ring. The [earlier guide from v2 to v3](https://github.com/sebastienpalcoux/grothendieck-ring-classification/blob/0521dc3ecbf08093bb7e2ecd0138ae534b72d0ba/docs/RANK8_CHANGES.md) preserves the page references of that edition. In the current numbering the two rings added in v3 are [No. 98](../manuscripts/revised/rank8.pdf#page=425) and [No. 129](../manuscripts/revised/rank8.pdf#page=1011). The four former candidates A1–A4 are now Nos. 94, 127, 131 and 134.

## The character at two

Huixuan He identified an error in the use of Lemma 22.10 in Proposition 38.7 of v3. The local quadratic character is the odd character of conductor eight, with values +1, +1, −1, −1 on the classes 1, 3, 5, 7. Passing to the vacuum Fourier vector preserves this character. The two opposite eighth roots used to obtain a contradiction need not occur.

The [corrected argument and equation (38.8)](../manuscripts/revised/rank8.pdf#page=287) allow one more fusion rule. He communicated the rule and the two-orbit construction. [Theorem 38.10](../manuscripts/revised/rank8.pdf#page=292) realizes it by a unitary category over the product of Fibonacci and semion. Its global dimension generates the cyclic quartic field of conductor forty. [Proposition 38.12](../manuscripts/revised/rank8.pdf#page=295) determines the orientation and the odd twist exponents in the centralizer.

The new entry has two invertibles and trivial universal grading. It brings the number of nonsimple rings to 116, the number with a nonidentity invertible to 105 and the number with dimension field of degree four to 17. The maximum multiplicity is still 42.

## Changes to the proofs

Each of the seven papers states the results it needs from [Local integrality and Brauer theory, v2](https://hexagonmath.org/2612.06459v2). The local estimates apply to the two character orders of the sphericalization. In rank eight they shorten the arguments for quadratic pairs, the matrix case and several higher-degree fields.

The [subfactor paper](../manuscripts/revised/rank8-subfactors/Seven_subfactors.pdf) constructs the models of Nos. 102, 121–124, 128, 129 and 133 independently. [Section 184.1](../manuscripts/revised/rank8.pdf#page=929) identifies their based rings, with an ordered comparison for No. 129. The [seven graph pairs](https://sebastienpalcoux.github.io/grothendieck-ring-classification/constructions.html#seven-subfactors) and [four Morita classes](../manuscripts/revised/rank8-subfactors/Seven_subfactors.pdf#page=28) explain how these eight models are related.

The construction of [No. 131](../manuscripts/revised/rank8.pdf#page=1312) uses the corrected algebra over No. 127. The Frobenius pairing satisfies the two triangle identities. The proof passes to unitary bimodules and splits the range projections.

## Verification

The [coefficient data](../manuscripts/revised/verification/rank8/checks/he40.json), [driver](../manuscripts/revised/verification/rank8/checks/he40.py) and [exact arithmetic](../manuscripts/revised/verification/rank8/checks/he40.cc) verify the unitary associator for No. 103, including 54,725 scalar pentagon entries. See the [output](../manuscripts/revised/verification/rank8/checks/expected.txt#L2402-L2410). From the [verification directory](../manuscripts/revised/verification/rank8/README.md) run

~~~sh
python3 -B checks/replay.py inventory he40
~~~

The [calculation index](../manuscripts/revised/verification/rank8/checks/index.md) links all 582 entries to their expected output. The computational audit covered the full set and repeated the affected calculations after subsequent proof changes. The [Atlas comparison](../manuscripts/revised/catalogues/compare_rank8.py) separately checks 49,152 coefficients under 96 basis permutations. Complete human verification is pending.
