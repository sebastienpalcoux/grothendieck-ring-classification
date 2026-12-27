# Verification of four graph connections

The [verification driver](verify.py) runs independently of the rank-eight classification. See the [recorded run](verified-run.txt) for the output. The input to each PARI/GP calculation is the connection data or the signed-cup data in that file. It constructs the even tensors before the Python driver compares them with the five rank-eight fusion tables.

## Running the checks

Use Python 3.9 or later and PARI/GP on a 64-bit system. The Python driver uses the standard library only. The tests were run with PARI/GP 2.17.3. Put the executable `gp` on the command search path. Run from this directory.

```sh
python3 verify.py
python3 -B check_exposition.py
```

The [exposition check](check_exposition.py) reads the [source](../Four_subfactors.tex) and [drawings](../figures/). It compares the edges of Figures 1–4 with the incidence matrices and checks the odd ranks and the six-decimal approximations to the indices. For each shading it counts length-2n walks from the root back to itself. The counts agree with the Catalan numbers through the stated supertransitivity and first exceed them at the next step. It also checks the ring labels, dualities, largest coefficients and all 2,560 entries of the five expanded fusion tables. Only the display check of the six-decimal indices uses floating-point arithmetic.

To generate the five tensors directly from the four connections, use the following commands. The first command works in a directory containing only the four GP files and `verify.py`. It does not read `fusion.json`. The second compares the result with this edition.

```sh
python3 -B verify.py --emit > rebuilt.json
cmp rebuilt.json fusion.json
```

For a shorter first test or for parallel replay on a machine with adequate memory, use either of the following commands.

```sh
python3 verify.py silverpair
python3 verify.py --jobs 4
```

The driver requests a 768 MB PARI stack per active process. Allow several minutes for the larger path-basis computations. Any GP error, diagnostic on standard error, truncated transcript, or failed Python comparison stops a successful run. Each completed test prints its two lists of fibre dimensions and a PASS line. To inspect the raw tensors, replace the filename as appropriate in the following command.

```sh
gp -fq -s 768M b27.gp </dev/null
```

## Mathematical scope

| File | Rank-eight labels | Even ranks | Odd rank | Index |
| --- | --- | --- | --- | --- |
| [b27.gp](b27.gp) | B27 | 8 and 8 | 6 | 8 cos²(π/7) |
| [q4.gp](q4.gp) | Q16R | 8 and 12 | 8 | 4 + √13 |
| [silverpair.gp](silverpair.gp) | S1 and S5 | 8 and 8 | 6 | 4 + √2 |
| [silverfourth.gp](silverfourth.gp) | S4 | 8 and 8 | 8 | 11 + 6√2 |

Each computation checks the metric and duality identities for the generating matrices and the cyclic direct-sum calculations from both choices of initial sector. The signed-cup calculation also reconstructs the two interchange maps from [89 orbits of seeds](silverfourth.gp#L43-L133), verifies the slide identities and treats the two copies at the repeated edge separately. Modular reduction selects path vectors and certifies nonvanishing of minors. The intertwining identities are tested over the number fields in characteristic zero. No tolerance for numerical residuals is used.

The final data for each file consist of fibre totals and the even multiplication tensor for each side, followed by the two incidence matrices, the two odd duality matrices, and a completion marker. For a simple from one side and a simple from the other, the multiplicity of the unit in their product is the dimension of the return fibre at the unit. The last two matrices tabulate this quantity in both orders. The Python driver checks both odd dualities. Identical odd labels correspond for B27, Q16R and S1/S5. In the common picture for S4 the odd positions are matched by (2 3)(4 5), fixing the other labels, exactly as on the even positions. Equal based rings at the two ends would not by themselves establish equivalence of the two tensor categories.

The driver compares each rank-eight tensor with the corresponding entry in [fusion.json](fusion.json). The convention is that `N[i][j][k]` counts copies of k in the product of i and j, with zero the unit. The program generates the extra rank-twelve tensor. Both sides are checked for the unit, nonnegative integer entries, duality, Frobenius reciprocity, associativity, connectedness of the incidence graph and the equality of its even Gram matrix with right multiplication by the canonical object. Zero-based labels are used in the driver. A digit repeated in an incidence word denotes a repeated edge.

The index values in the table are the largest roots of the Gram polynomials below. In particular, the two Gram polynomials for Q16R have different nonzero factors even after removing powers of x.

| Graph | Characteristic polynomial of the even Gram matrix |
| --- | --- |
| B27, either side | x²(x−1)²(x−2)(x³−10x²+24x−8) |
| Q16R | x²(x−1)(x−2)(x−3)²(x²−8x+3) |
| Q16R opposite | x⁴(x−1)(x−2)²(x−3)³(x²−8x+3) |
| S1 and S5 | x²(x−1)²(x²−4x+2)(x²−8x+14) |
| S4, either side | x²(x−1)²(x²−6x+1)(x²−22x+49) |

The driver verifies these polynomials using exact integer traces. Identifying their largest roots, positivity of the specified real metrics, the categorical interpretation of the matrix identities, and passage to a subfactor are arguments for the text. This calculation does not classify fusion categories, prove uniqueness of any realization, or compute Drinfeld centers.

For the passage from a unitary multifusion category with two simple units and a generating arrow to a finite-depth subfactor planar algebra, see Grossman, Morrison, Penneys, Peters and Snyder, [Corollary 3.53](https://arxiv.org/pdf/1810.06076#page=31), using the canonical spherical dual functor. For reconstruction see Guionnet, Jones and Shlyakhtenko, [Theorem 8](https://arxiv.org/pdf/0712.2904#page=29).

## Acknowledgments

The connection data and the original path calculations appeared in Sébastien Palcoux, [*Grothendieck rings of complex fusion categories: rank 8*, v1](https://hexagonmath.org/2612.04377v1). The links in the last column open the programs distributed with that version. The present programs adapt this material under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

| Construction | Original calculation in v1 | Original programs |
| --- | --- | --- |
| B27 | [§184](https://hexagonmath.org/pdf/2612.04377v1#page=884) | [b27.gp](https://github.com/sebastienpalcoux/grothendieck-ring-classification/blob/6ce3120ce55ba7bf5c27174b70f3509d9c876ac9/manuscripts/revised/verification/rank8/checks/b27.gp) |
| Q16R | [§208](https://hexagonmath.org/pdf/2612.04377v1#page=965) and [§209.1, Changing the starting sector](https://hexagonmath.org/pdf/2612.04377v1#page=969) | [q4.gp](https://github.com/sebastienpalcoux/grothendieck-ring-classification/blob/6ce3120ce55ba7bf5c27174b70f3509d9c876ac9/manuscripts/revised/verification/rank8/checks/q4.gp) and [q2.gp](https://github.com/sebastienpalcoux/grothendieck-ring-classification/blob/6ce3120ce55ba7bf5c27174b70f3509d9c876ac9/manuscripts/revised/verification/rank8/checks/q2.gp) |
| S1 and S5 | [§217](https://hexagonmath.org/pdf/2612.04377v1#page=998) | [silverpair.gp](https://github.com/sebastienpalcoux/grothendieck-ring-classification/blob/6ce3120ce55ba7bf5c27174b70f3509d9c876ac9/manuscripts/revised/verification/rank8/checks/silverpair.gp) |
| S4 | [§219](https://hexagonmath.org/pdf/2612.04377v1#page=1002) | [silverfourth.gp](https://github.com/sebastienpalcoux/grothendieck-ring-classification/blob/6ce3120ce55ba7bf5c27174b70f3509d9c876ac9/manuscripts/revised/verification/rank8/checks/silverfourth.gp) |

The original calculation for S1 and S5 treated both starting sectors. For Q16R, the calculation on the opposite side in §209.1 gives the even part of rank twelve. The present programs combine the two Q16R calculations, check the opposite starting sector also for B27 and S4, and record the incidence and odd-duality matrices in all four cases. They reconstruct the five rank-eight multiplication tables directly from the connections.
