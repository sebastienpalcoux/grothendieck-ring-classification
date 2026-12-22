# Rank eight · Changes since Hexagon v2

The [current manuscript](../manuscripts/revised/rank8.pdf) by Sébastien Palcoux and Kai Wang lists **133 rings**, including 98 commutative and 35 noncommutative rings. Two additional models account for the difference from the 131 entries in [Hexagon v2](https://hexagonmath.org/2612.04377v2). The mathematical audit and full computational replay are paused pending further review.

## Finding an entry in Table 1

The numbers below refer to the [current table](../manuscripts/revised/rank8.pdf#page=6). The [v2 catalogue](https://github.com/sebastienpalcoux/grothendieck-ring-classification/blob/b21a117a1793efbee902f9c89c8fc74146fe4634/manuscripts/revised/catalogues/rank8.json) and the [current catalogue](../manuscripts/revised/catalogues/rank8.json) give the multiplication rules.

| Hexagon v2 | Current number | Model for an added entry |
| --- | --- | --- |
| 1–97 | 1–97 | |
| — | **98** | [Liu’s fixed point model and an equivariantization](../manuscripts/revised/rank8.pdf#page=417) |
| 98–126 | 99–127 | |
| — | **128** | [Morita partner of maximum multiplicity 17](../manuscripts/revised/rank8.pdf#page=1015) |
| 127–131 | 129–133 | |

For readers of [Hexagon v1](https://hexagonmath.org/2612.04377v1), Nos. 1–93 keep their numbers. Nos. 94–96, 97–123, 124, 125 and 126–127 become Nos. 95–97, 99–125, 127, 129 and 131–132, respectively. The four candidates A1, A2, A3 and A4 have unitary models at Nos. 94, 126, 130 and 133.

The [cases left open in v2](https://github.com/sebastienpalcoux/grothendieck-ring-classification/blob/b21a117a1793efbee902f9c89c8fc74146fe4634/manuscripts/revised/verification/rank8/pending.tex) are excluded in the current manuscript. [Table 2](../manuscripts/revised/rank8.pdf#page=9) lists the degree-eight exclusions at even field norm. The [conclusion](../manuscripts/revised/rank8.pdf#page=2172) identifies No. 48 as the only ring with dimension field of degree eight.

## Proof corrections

This list follows the [archived account of the corrections](https://github.com/sebastienpalcoux/grothendieck-ring-classification/blob/f7f21784d40a1fc8363fa0a7bedd4a6c3f35bc4c/manuscripts/revised/rank8.tex#L816-L943). The links below use the numbering and pages of the [current PDF](../manuscripts/revised/rank8.pdf).

### The two additional rings

In [Theorem 59.16](../manuscripts/revised/rank8.pdf#page=413) the second indicator at a moving codegree $F$ of odd norm is $F/\sigma(F)$, where $\sigma$ is inverse Frobenius at two. The earlier calculation imposed the value one on the shorter of two moving pairs and on a repeated pair. At discriminant five, two is inert. Keeping the correct mean allows $54$ first choices in place of $45$. The additional dimension at $(n,k)=(3,20)$ gives precisely No. 98. [Lemma 59.15](../manuscripts/revised/rank8.pdf#page=413) determines the duality and [Theorem 59.17](../manuscripts/revised/rank8.pdf#page=417) gives its model.

For No. 128 the matrix label $B$ occurs twice in induction of the unit. The diagonal entry $S_{B,B}$ is therefore $3/4$, as explained in the [induction calculation](../manuscripts/revised/rank8.pdf#page=595) after the proof of [Theorem 83.4](../manuscripts/revised/rank8.pdf#page=593). This removes the earlier obstruction. [Theorem 209.4](../manuscripts/revised/rank8.pdf#page=1015) realizes the ring. The remaining corrections below do not change the list.

### Integral cases

In [Lemma 10.4](../manuscripts/revised/rank8.pdf#page=76) we include the prefix $9,11,15$. In [Proposition 17.1](../manuscripts/revised/rank8.pdf#page=114) we finish the last three tables directly by character inversion. In [Theorem 18.1](../manuscripts/revised/rank8.pdf#page=120) the dimension $816$ fails divisibility, and in the four-line quotient the endpoint choices $M=145,625$ are excluded by solvability.

### Subcategories and stabilizers

For the distinct stabilizers in [Theorem 23.8](../manuscripts/revised/rank8.pdf#page=175), invariance of a product allows whole orbit sums. We give a new proof using overlaps in induction and reduction of spherical dimensions at two.

At $b=14$ in [Lemma 28.2](../manuscripts/revised/rank8.pdf#page=225), the difference $u-2/u$ is $2\sqrt2$. Comparing constant coefficients gives the contradiction directly.

In [Theorem 28.3](../manuscripts/revised/rank8.pdf#page=225) we give the crossing argument for both multiplicities of $r$ in $r^2$ and explain how the copy of the unit removes the twist.

For the two surviving rows of the small-exponent calculation in [Section 31](../manuscripts/revised/rank8.pdf#page=237) the square-free radicands are $70$ and $34$.

In [Theorem 33.1](../manuscripts/revised/rank8.pdf#page=246) we include both complementary rows in the Fourier norm, doubling their stated contribution.

For six lines in [Section 21](../manuscripts/revised/rank8.pdf#page=142), conductor $21$ allows both parities of $m$. In particular $18^2+12=21\cdot4^2$. We exclude $m=18$ using the relative center at the involution.

In [Proposition 54.2](../manuscripts/revised/rank8.pdf#page=355) the full Fourier pairing with $W_{10}$ determines both overlaps of $W_{01}$.

In [Theorem 45.1](../manuscripts/revised/rank8.pdf#page=313), applying the bounds on the two sums separately gives $731$ planes in place of $716$, with $172$ left after the congruences.

### Involutions

In [Theorem 51.1](../manuscripts/revised/rank8.pdf#page=329) the initial length test includes $2(2\pm\sqrt2)$. When $U=a$, the coefficient of $b_Q$ in $Sw$ is $i/4$. The former comparison with $60$ gives no contradiction. A second vector $w'$ and duality at each primitive eighth root give the impossible inequality $16\le8$.

In [Theorem 52.1](../manuscripts/revised/rank8.pdf#page=336) we take the Galois parameter $37$ in the dyadic argument to fix the ternary factor.

At the free central involution two negative eigenvalues of duality allow two transpositions on the four additional scalar labels. We treat that case in [Lemmas 62.6](../manuscripts/revised/rank8.pdf#page=483)–[62.7](../manuscripts/revised/rank8.pdf#page=484) and [Proposition 64.6](../manuscripts/revised/rank8.pdf#page=496).

In [Theorem 59.6](../manuscripts/revised/rank8.pdf#page=393) we use the lower bound $34$ for $1+(3+2\sqrt2)^2$. The interval test still leaves the same $21$ intervals.

In [Theorem 59.8](../manuscripts/revised/rank8.pdf#page=398) the moving pair need not satisfy [(59.23)](../manuscripts/revised/rank8.pdf#page=399). We test the additional columns individually before listing the distinct tuples.

In [Proposition 60.6](../manuscripts/revised/rank8.pdf#page=430) we apply the unit bound on the indicator difference only at odd conductors. Two positive choices at $(5,8,40)$ remain in the bounded calculation. Both have $D>10^{10}$, enough for the subsequent exclusions.

### The quintic field of conductor eleven

For $(12,12,396)$ the valuation at three of $329/396$ is $-2$, so the valuation test in [Proposition 25.16](../manuscripts/revised/rank8.pdf#page=194) allows this triple. We exclude a quadratic pair by the determinant and character orthogonality. For rational twelves the local partner condition fails at three.

### Cubic and quadratic fields

In [Theorem 148.1](../manuscripts/revised/rank8.pdf#page=837) we exclude the exceptional cubic shape by the moment inequality, since the mass bound of [Lemma 2.10 of the rank-seven paper](../manuscripts/revised/rank7.pdf) assumes rational complementary codegrees.

In [Lemma 95.4](../manuscripts/revised/rank8.pdf#page=666) a constant $s$ forces a supplementary ordinary index of order at least $n$. The contradiction in the application uses the absence of such an index.

In [Theorem 190.1](../manuscripts/revised/rank8.pdf#page=947) the relative trace of two rows starts with $2$. The $402$ choices before the unit equation become $398$. Six fail a relative trace test, leaving the same $392$ choices for the final cube test.

In [Theorem 205.1](../manuscripts/revised/rank8.pdf#page=1001) we retain one further distribution of twists, with one additional twist-one label, until the third indicator excludes it.

In [Theorem 215.1](../manuscripts/revised/rank8.pdf#page=1038) the lattice exponent is $1+\lceil v_2(D)\rceil$, giving the same endpoint test at $x=1/2$.

In [Lemma 223.1](../manuscripts/revised/rank8.pdf#page=1060) we exclude the last line of [Theorem 196.1](../manuscripts/revised/rank8.pdf#page=977) over $\mathbb{Q}(\sqrt5)$ when the two negative entries are on the second moving pair. This justifies using source entry three in [Theorems 223.2](../manuscripts/revised/rank8.pdf#page=1062), [225.1](../manuscripts/revised/rank8.pdf#page=1066) and [226.1](../manuscripts/revised/rank8.pdf#page=1069).

For discriminants five and twelve, the coefficients $C_i$ in the unit recurrence grow separately on the two parities. The corrected loops retain both parities. Eight more dimension tuples in the four-pair calculation all fail the next test. We also give the full expression for the moments in [(236.2)](../manuscripts/revised/rank8.pdf#page=1098).

In [Theorem 60.26](../manuscripts/revised/rank8.pdf#page=459) the revised dimension bound retains $D=480+336\sqrt2$. Rotation parity gives $Q_0\in\frac{1}{12}\mathbb{Z}$, incompatible with the trace bounds.

In [Lemma 192.2](../manuscripts/revised/rank8.pdf#page=959), for $n$ even and $i$ odd the correct factorization is $T_n-T_i=L_{n-i}L_{n+i}$. We give the resulting divisibility argument in full.

### The pentagon

In [Lemma 321.2](../manuscripts/revised/rank8.pdf#page=1308) we correct the order of the two factors from the inverse short path. The linear term and the norm estimate are unchanged.
