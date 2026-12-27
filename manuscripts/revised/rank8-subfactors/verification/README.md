# Verification of the seven subfactors

The [driver](verify.py) starts with the path data of the [paper](../Seven_subfactors.pdf) and the three two-summand algebras. It uses no list of possible dual rings, no rank-eight classification and no census. The [recorded run](verified-run.txt) gives counts and intermediate data. The [exposition report](exposition.txt) records the checks of the text and diagrams.

## Running the checks

Use Python 3.10 or later with the standard library and a 64-bit PARI/GP executable named `gp` on the command search path. This copy was checked with GP 2.17.3. In this directory run

```sh
python3 -B verify.py --jobs 3
python3 -B check_exposition.py
```

Each concurrent GP process gets a 768 MB PARI stack. Omit `--jobs 3` for sequential execution. Allow several minutes. To start with just Figures 3 and 7, use `python3 -B verify.py silverpair`. The four available case names are `b27`, `q4`, `silverpair` and `silverfourth`. Each case includes all the constructions that start with that connection.

The two exports below work in a clean directory containing just the GP files, [verify.py](verify.py) and [morita.py](morita.py). They regenerate the two data files. In the distributed directory one can compare them byte for byte as follows.

```sh
python3 -B verify.py --jobs 3 --emit > rebuilt-fusion.json
cmp rebuilt-fusion.json fusion.json
python3 -B verify.py --jobs 3 --actions > rebuilt-actions.json
cmp rebuilt-actions.json actions.json
```

## The construction calculations

| Figures | Programs, read in order | Checks |
| --- | --- | --- |
| 1 | [b27.gp](b27.gp) | B27 at both roots, including the two odd terminal labels |
| 2, 5, 6 | [q4.gp](q4.gp), [bimodules.gp](bimodules.gp), [q10.gp](q10.gp), [q17.gp](q17.gp) | Q16R and the rank-twelve corner, the two coproducts on 1 + U₈, the four algebra classes on 1 + U₇ and the trace ratio 3/2 |
| 3, 7 | [silverpair.gp](silverpair.gp), [bimodules.gp](bimodules.gp), [s3.gp](s3.gp) | S1, S5, the two columns for 1 + X₆ and the trace ratio 1 |
| 4 | [silverfourth.gp](silverfourth.gp), [sign.gp](sign.gp) | Both S4 corners and the negative pivotal sign at X₁ in each |

The first program in each row checks the generating matrices and cups, both closures and the ordered products at the two roots. A finite-field minor certifies independence of selected paths. The actual intertwining identities are tested over number fields. The GP code in [bimodules.gp](bimodules.gp) propagates the maps on paths and calculates the two commutator traces of §8.3. In Figure 6 the calculation reduces coassociativity to rank-one symmetric matrices. The four common eigenlines count algebra isomorphism classes in the fixed category.

The [enumeration](morita.py) factors the principal Gram matrix, recovers the left action, then factors the Gram matrix on **ordered pairs** of odd vertices. A sign test and, when needed, the traces isolate the possible dual actions. The program solves for the ordered products, tests associativity and in case (a) applies the formal-codegree tests. The two solutions in case (c) differ by the displayed relabeling. The bounds, surviving counts and permutations are in §8.4. The driver verifies integer Gram polynomials, right multiplication by the canonical objects, dual pairings, generation and the fusion axioms. The index and Morita arguments are proved in the article.

## Reading the output

* [fusion.json](fusion.json) contains `N[i][j][k]` for the coefficient of basis element `k` in the **ordered** product `i j`, the involution `dual` and the maximum `mu`. Labels start at zero. In Q17N, `N[2][3][4] = 1` and `N[3][2][4] = 2`.
* [actions.json](actions.json) contains the rank-twelve tensor under `U`. For each of Q10R, Q17N and S3 it gives the principal label `z`, all odd ranks before the action tests, counts, the two incidence matrices `B,D`, the two actions `H,K`, the restrictions and both indicator vectors. The dual incidence matrix takes column zero of each right action. The restriction column for `b` is column `dual[b]` of `B Dᵗ`.
* [check_exposition.py](check_exposition.py) parses the [LaTeX source](../Seven_subfactors.tex) and [SVG drawings](../figures/). It checks edge multiplicities, the two shadings of each figure, the odd ranks, the first departure from the Catalan dimensions, the displayed input squares and intermediate counts, the dimension equations and all 4,096 table entries, including the eight reverse-order exceptions. Decimal rounding and the positions of labels in the drawings are presentation checks. The algebraic tests use exact arithmetic.

For the passage from a unitary multifusion category with two simple units and a generating arrow to a finite-depth subfactor planar algebra, see Grossman, Morrison, Penneys, Peters and Snyder, [Corollary 3.53](https://arxiv.org/pdf/1810.06076#page=31), using the canonical spherical dual functor. For reconstruction see Guionnet, Jones and Shlyakhtenko, [Theorem 8](https://arxiv.org/pdf/0712.2904#page=29).

## Acknowledgments

The connection data and the original path calculations appeared in Sébastien Palcoux, [*Grothendieck rings of complex fusion categories: rank 8*, v1](https://hexagonmath.org/2612.04377v1). The present programs adapt this material under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

| Construction | Original calculation | Original programs |
| --- | --- | --- |
| B27 | [§184](https://hexagonmath.org/pdf/2612.04377v1#page=884) | [b27.gp](https://github.com/sebastienpalcoux/grothendieck-ring-classification/blob/6ce3120ce55ba7bf5c27174b70f3509d9c876ac9/manuscripts/revised/verification/rank8/checks/b27.gp) |
| Q16R | [§208](https://hexagonmath.org/pdf/2612.04377v1#page=965) and [§209.1, Changing the starting sector](https://hexagonmath.org/pdf/2612.04377v1#page=969) | [q4.gp](https://github.com/sebastienpalcoux/grothendieck-ring-classification/blob/6ce3120ce55ba7bf5c27174b70f3509d9c876ac9/manuscripts/revised/verification/rank8/checks/q4.gp) and [q2.gp](https://github.com/sebastienpalcoux/grothendieck-ring-classification/blob/6ce3120ce55ba7bf5c27174b70f3509d9c876ac9/manuscripts/revised/verification/rank8/checks/q2.gp) |
| S1 and S5 | [§217](https://hexagonmath.org/pdf/2612.04377v1#page=998) | [silverpair.gp](https://github.com/sebastienpalcoux/grothendieck-ring-classification/blob/6ce3120ce55ba7bf5c27174b70f3509d9c876ac9/manuscripts/revised/verification/rank8/checks/silverpair.gp) |
| S4 | [§219](https://hexagonmath.org/pdf/2612.04377v1#page=1002) | [silverfourth.gp](https://github.com/sebastienpalcoux/grothendieck-ring-classification/blob/6ce3120ce55ba7bf5c27174b70f3509d9c876ac9/manuscripts/revised/verification/rank8/checks/silverfourth.gp) |
| Q10R | [v1, §209](https://hexagonmath.org/pdf/2612.04377v1#page=969) | [q2.gp](https://github.com/sebastienpalcoux/grothendieck-ring-classification/blob/59a6ccc7540607e4a13291efadc0bdbf21cf1ea9/manuscripts/revised/verification/rank8/checks/q2.gp) |
| Q17N | [v3, §§209.5–209.6](https://hexagonmath.org/pdf/2612.04377v3#page=1015) | [q17.gp](https://github.com/sebastienpalcoux/grothendieck-ring-classification/blob/59a6ccc7540607e4a13291efadc0bdbf21cf1ea9/manuscripts/revised/verification/rank8/checks/q17.gp) |
| S3 | [v1, §218](https://hexagonmath.org/pdf/2612.04377v1#page=1000) | [silverthird.gp](https://github.com/sebastienpalcoux/grothendieck-ring-classification/blob/59a6ccc7540607e4a13291efadc0bdbf21cf1ea9/manuscripts/revised/verification/rank8/checks/silverthird.gp) |

The construction on 1 + U₇ appears in the [joint version by Sébastien Palcoux and Kai Wang](https://hexagonmath.org/2612.04377v3). The last three program links point to the preserved versions of the corresponding routines. The coproduct data and parts of the path calculations are adapted under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The graph reconstruction uses all odd vertices, with a simultaneous test of the two indicator vectors and a comparison of two commutator traces. These arguments and the test in [sign.gp](sign.gp) are given in §§8–9 of the [present paper](../Seven_subfactors.pdf).
