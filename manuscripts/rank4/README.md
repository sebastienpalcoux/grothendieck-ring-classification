# Grothendieck rings of complex fusion categories: rank 4

[Revised PDF · 12 pages](../revised/rank4.pdf) · [LaTeX](../revised/rank4.tex) · [Reproduction package](../revised/verification/rank4-reproduction.zip) · [Verification guide](../revised/verification/rank4/README.md)

The revised classification by Jingcheng Dong, Sébastien Palcoux and Arnaud Plessis gives a proof by hand for all 15 rings.

## Previous edition and evidence

**[Read the revised manuscript · 21 pages](../rank4.pdf)** ·
[Standalone TeX source](../rank4.tex) ·
[Hexagon source archive](../hexagon/hexagon-rank-4-source.zip) ·
[Current verification package](https://github.com/sebastienpalcoux/fusion-categories-rank-four/blob/6dd8503a438b5c8cfcc564afdfb8a9dc048400b7/supplementary/README.md)

Revised 8 December 2026, by **Jingcheng Dong, Sébastien Palcoux and Arnaud Plessis**.
[Hexagon record](https://hexagonmath.org/2611.00645) · [Source identities](../hexagon/rank4-source-identities.json).

Hexagon status: **submitted 2026-12-08; compiled successfully; awaiting moderation**.

## Source and publication versions

The [dedicated rank-four repository](https://github.com/sebastienpalcoux/fusion-categories-rank-four) is the authoritative source for the manuscript and supplementary code, data and certificates. Its journal title is *Classifying Grothendieck rings of rank-four fusion categories*. The files here are a generated publication snapshot with the series title above. Their abstract, introduction, mathematical content and authors are identical. The [pinned upstream revision](https://github.com/sebastienpalcoux/fusion-categories-rank-four/tree/6dd8503a438b5c8cfcc564afdfb8a9dc048400b7) and title-only derivation are recorded in the source identities.

## Result and verification

The paper treats arbitrary rank-four complex fusion categories. It first proves sphericality and the existence of a pseudo-unitary model for their Grothendieck rings. Central induction and Frobenius–Schur indicators give the uniform bound FPdim < 3600. A complete census of **8,977 rings** then yields **8,962 exclusions and 15 model rings**, each with a unitary categorification. The sharp dimension bound is 24 + 12√3 and the maximum multiplicity is 6.

Run the [common verifier](https://github.com/sebastienpalcoux/fusion-categories-rank-four/blob/6dd8503a438b5c8cfcc564afdfb8a9dc048400b7/supplementary/check.py) from the root of the dedicated repository:

```sh
python3 supplementary/check.py
```

The [verification guide](https://github.com/sebastienpalcoux/fusion-categories-rank-four/blob/6dd8503a438b5c8cfcc564afdfb8a9dc048400b7/supplementary/README.md) gives dependencies, commands and the exact scope of the finite checks. Mathematical proofs and cited categorical constructions have their stated roles in the paper; the finite checks are not Lean certification.

## Previous publication and historical evidence

- [Hexagon v1](https://hexagonmath.org/2611.00645v1): the 19 November 50-page paper by Sébastien Palcoux. Its [source](https://github.com/sebastienpalcoux/grothendieck-ring-classification/blob/4903bd632a2a8da466087553a00b09b64c59a485/manuscripts/rank4.tex), [PDF](https://github.com/sebastienpalcoux/grothendieck-ring-classification/blob/4903bd632a2a8da466087553a00b09b64c59a485/manuscripts/rank4.pdf), [source identities](../hexagon/source-identities.json) and [sphericality verifier](../../supplements/rank4/sphericality/README.md) are preserved.
- [Earlier unrestricted and finite-range articles](papers/README.md), with their original sources and data.
- [Earlier unrestricted verification](../../supplements/rank4/unrestricted/README.md) and [census through multiplicity 128](../../supplements/rank4/PUBLIC_REPLAY.md).
- Dong–Palcoux–Plessis, [earlier pivotal classification](https://arxiv.org/abs/2609.33272).
- [All manuscripts](../README.md).
