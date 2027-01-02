# Revised classification manuscripts

The seven classification papers give **267 Grothendieck rings** up to based isomorphism. The counts in ranks two through eight are **2, 5, 15, 17, 61, 33 and 134**. The proofs in ranks two through five can be read by hand. The proofs in ranks six through eight use exact finite calculations. Complete human verification is pending.

[Hexagon editions and earlier deposits](../hexagon/README.md) · [Guide to the rank-eight correction](../../docs/RANK8_CHANGES.md)

## Two independent papers

| Paper | PDF | Pages | LaTeX | Supplement | Complete source |
|---|---|---:|---|---|---|
| Local integrality and Brauer theory for modular categories | [PDF](local-integrality-brauer/Local_Integrality_and_Brauer_Theory.pdf) | 85 | [TeX](local-integrality-brauer/Local_Integrality_and_Brauer_Theory.tex) | [Computations](local-integrality-brauer/README.md) | [ZIP](local-integrality-brauer/Local_Integrality_and_Brauer_Theory.zip) |
| New rank-eight fusion categories from new supertransitive subfactors | [PDF](rank8-subfactors/Seven_subfactors.pdf) | 31 | [TeX](rank8-subfactors/Seven_subfactors.tex) | [Graphs](rank8-subfactors/figures/) and [exact verification](rank8-subfactors/verification/README.md) | [ZIP](rank8-subfactors/Seven_subfactors.zip) |

Local integrality is used from rank two onward. The [subfactor paper](rank8-subfactors/README.md) supplies eight models in four Morita classes from seven inclusions. Each paper develops its results independently of the classifications.

## Classifications and related papers

| Manuscript | PDF | Pages | TeX | Manuscript source |
|---|---|---:|---|---|
| Grothendieck rings of complex fusion categories: rank 2 | [PDF](rank2.pdf) | 2 | [TeX](rank2.tex) | [ZIP](hexagon/rank2-source.zip) |
| Grothendieck rings of complex fusion categories: rank 3 | [PDF](rank3.pdf) | 4 | [TeX](rank3.tex) | [ZIP](hexagon/rank3-source.zip) |
| Grothendieck rings of complex fusion categories: rank 4 | [PDF](rank4.pdf) | 12 | [TeX](rank4.tex) | [ZIP](hexagon/rank4-source.zip) |
| Grothendieck rings of complex fusion categories: rank 5 | [PDF](rank5.pdf) | 29 | [TeX](rank5.tex) | [ZIP](hexagon/rank5-source.zip) |
| Grothendieck rings of complex fusion categories: rank 6 | [PDF](rank6.pdf) | 95 | [TeX](rank6.tex) | [ZIP](hexagon/rank6-source.zip) |
| Braidings, Morita equivalences and arithmetic of rank-six fusion categories | [PDF](rank6-companion.pdf) | 100 | [TeX](rank6-companion.tex) | [ZIP](hexagon/rank6-companion-source.zip) |
| Grothendieck rings of complex fusion categories: rank 7 | [PDF](rank7-v4.pdf) | 156 | [TeX](rank7-v4.tex) | [ZIP](hexagon/rank7-v4-source.zip) |
| Rigidity of the exceptional rank-seven ring and two Fibonacci Hecke duals | [PDF](rank7-hecke.pdf) | 19 | [TeX](rank7-hecke.tex) | [ZIP](hexagon/rank7-hecke-source.zip) |
| A pivotal A₂ spider in rank seven and a second unitary construction | [PDF](rank7-spider.pdf) | 16 | [TeX](rank7-spider.tex) | [ZIP](hexagon/rank7-spider-source.zip) |
| Two rank-seven fusion rings of dimension 80 + 32√5 | [PDF](rank7-obstruction.pdf) | 7 | [TeX](rank7-obstruction.tex) | [ZIP](hexagon/rank7-obstruction-source.zip) |
| Grothendieck rings of complex fusion categories: rank 8 | [PDF](rank8.pdf) | 2207 | [TeX](rank8.tex) | [ZIP](hexagon/rank8-source.zip) |

The 95-page rank-six classification contains all four new constructions, including the two Morita-equivalent quartic models and the near-group model $C_5+40$. Its separate companion develops the results on braidings, centers, Morita equivalences and fields of definition.

## Rank seven

The [156-page revision](rank7-v4.pdf) uses [Frobenius divisibility](https://hexagonmath.org/2612.01644v4) and companion results. The 33 rings, their ordering and the sharp bounds are unchanged. See the [proof changes](verification/rank7-v4/CHANGES.md), [theorem concordance](verification/rank7-v4/concordance.tsv) and [verification guide](verification/rank7-v4/README.md).

Numbered references in rank eight use [Hexagon v3](https://hexagonmath.org/2612.01766v3). Its [193-page PDF](rank7.pdf), [TeX](rank7.tex), [source ZIP](hexagon/rank7-source.zip), [programs](verification/rank7/README.md) and [reproduction ZIP](verification/rank7-reproduction.zip) retain their original paths. In particular, v3 gives the full five-vertex star construction. The three companion papers above address exceptional ring rigidity, the pivotal spider and two exclusions at multiplicity four.

## Rank eight

The [joint paper](rank8.pdf) by Sébastien Palcoux and Kai Wang classifies the rings without a census or a multiplicity bound. Of the 134 entries in [Table 1](verification/rank8/models.tex), 99 are commutative and 35 noncommutative. Exactly 116 have a proper nontrivial fusion subcategory. The [main theorem](rank8.pdf#page=3) states the result and [§748](rank8.pdf#page=2155) completes the proof.

**The eight even parts.** [Section 184.1](rank8.pdf#page=929) identifies Nos. 102, 121–124, 128, 129 and 133. The [comparison programs](verification/rank8/evenparts/README.md) recover the ordered products from the characters and check them against the [eight fusion tables](rank8-subfactors/verification/fusion.json). The [seven graph pairs](rank8-subfactors/README.md) belong to the independent construction paper.

**Local integrality.** Ranks two through eight recall the necessary results of [Local Integrality v2](https://hexagonmath.org/2612.06459v2) before using them in a proof. The labels beginning with L are local to each paper. The [rank-eight list](verification/rank8/Local-integrality.md) gives the 35 statements, their pages and their original references.

**Finding a ring.** The [proof index](verification/rank8/PROOFS.md) gives the identification, construction, source and page for each ring. It also gives its row in [Hexagon v3](https://hexagonmath.org/2612.04377v3). No. 103 is the [Fibonacci and semion model](https://sebastienpalcoux.github.io/grothendieck-ring-classification/constructions.html#Rank8-H40) of [Theorem 38.10](rank8.pdf#page=292). The earlier rows 103–133 move forward by one. See the [correction guide](../../docs/RANK8_CHANGES.md).

**Comparison with the Atlas.** The [basis maps](catalogues/rank8-atlas.json) identify all 96 realized rings in the census through multiplicity three. [R8_3_928](https://sebastienpalcoux.github.io/grothendieck-ring-classification/case.html?id=R8_3_928) and [R8_3_1154](https://sebastienpalcoux.github.io/grothendieck-ring-classification/case.html?id=R8_3_1154) are Nos. 94 and 96. The [comparison program](catalogues/compare_rank8.py) is separate from the classification proof.

**Earlier candidates.** The four candidates of [v1](https://hexagonmath.org/2612.04377v1) have unitary constructions. See [A1, No. 94](verification/rank8/checks/a1.py), [A2, No. 127](verification/rank8/checks/a2.py), [A3, No. 131](verification/rank8/checks/a3.py) and [A4, No. 134](verification/rank8/checks/a4.py).

**Table correction.** In row 17 the two free quaternion orbits are inverse and the corresponding simples are dual. Their mixed product contains the unit. The recognition value is 126. The table, tensor, code and reproduction package incorporate this correction.

## Data and verification

| Rank | Catalogue | Source fragments, tables and reproduction guide |
|---|---|---|
| 4 | [JSON](catalogues/rank4.json) | [ZIP](verification/rank4-reproduction.zip) · [Browse the checks](verification/rank4/README.md) |
| 5 | [JSON](catalogues/rank5.json) | [ZIP](verification/rank5-reproduction.zip) · [Browse the checks](verification/rank5/README.md) |
| 6 | [JSON](catalogues/rank6.json) | [ZIP](verification/rank6-reproduction.zip) · [Browse the checks](verification/rank6/README.md) |
| 7 | [JSON](catalogues/rank7.json) | [ZIP](verification/rank7-v4-reproduction.zip) · [Browse the checks](verification/rank7-v4/README.md) · [Concordance](verification/rank7-v4/concordance.tsv) |
| 8 | [JSON](catalogues/rank8.json) | [ZIP](verification/rank8-reproduction.zip) · [Guide](verification/rank8/README.md) · [Code](verification/rank8/checks) · [Transcript](verification/rank8/checks/expected.txt) |

The reproduction packages preserve the layouts used by the checkers. See the [verification instructions](../../docs/VERIFY.md) and the [582 entries in the rank-eight calculation index](verification/rank8/checks/index.md). For an editable manuscript, use the TeX link or unpack the manuscript ZIP. In the rank-eight ZIP keep `main.tex` and `part-two.tex` together and compile `main.tex`. The separate proof packages stay on GitHub. For the subfactor paper use its complete ZIP to include the graph drawings.

The [metadata](hexagon/metadata.json) give the page counts, PDF checksums and abstracts of the classification series and its rank-six and rank-seven companions. The [Hexagon guide](../hexagon/README.md) distinguishes earlier deposits from the GitHub editions.

The rank-four authors are Jingcheng Dong, Sébastien Palcoux and Arnaud Plessis. The rank-eight authors are Sébastien Palcoux and Kai Wang. Sébastien Palcoux is the author of the other classifications and the subfactor paper. The local integrality paper credits Dmitri Nikshych for suggesting the project and Sebastien Palcoux for prompting GPT-6.3 Astra. The papers include their individual AI disclosures.
