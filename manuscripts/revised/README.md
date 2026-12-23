# Revised classification manuscripts

The seven classification manuscripts give 2, 5, 15, 17, 61, 33 and 133 Grothendieck rings for ranks two through eight, respectively. The proofs in ranks two through five can be read by hand. The proofs in ranks six through eight use the finite exact calculations in the reproduction packages.

| Manuscript | PDF | Pages | TeX | Hexagon source |
|---|---|---:|---|---|
| Grothendieck rings of complex fusion categories: rank 2 | [PDF](rank2.pdf) | 2 | [TeX](rank2.tex) | [ZIP](hexagon/rank2-source.zip) |
| Grothendieck rings of complex fusion categories: rank 3 | [PDF](rank3.pdf) | 4 | [TeX](rank3.tex) | [ZIP](hexagon/rank3-source.zip) |
| Grothendieck rings of complex fusion categories: rank 4 | [PDF](rank4.pdf) | 11 | [TeX](rank4.tex) | [ZIP](hexagon/rank4-source.zip) |
| Grothendieck rings of complex fusion categories: rank 5 | [PDF](rank5.pdf) | 30 | [TeX](rank5.tex) | [ZIP](hexagon/rank5-source.zip) |
| Grothendieck rings of complex fusion categories: rank 6 | [PDF](rank6.pdf) | 98 | [TeX](rank6.tex) | [ZIP](hexagon/rank6-source.zip) |
| Braidings, Morita equivalences and arithmetic of rank-six fusion categories | [PDF](rank6-companion.pdf) | 100 | [TeX](rank6-companion.tex) | [ZIP](hexagon/rank6-companion-source.zip) |
| Grothendieck rings of complex fusion categories: rank 7 | [PDF](rank7.pdf) | 200 | [TeX](rank7.tex) | [ZIP](hexagon/rank7-source.zip) |
| Rigidity of the exceptional rank-seven ring and two Fibonacci Hecke duals | [PDF](rank7-hecke.pdf) | 19 | [TeX](rank7-hecke.tex) | [ZIP](hexagon/rank7-hecke-source.zip) |
| A pivotal A₂ spider in rank seven and a second unitary construction | [PDF](rank7-spider.pdf) | 16 | [TeX](rank7-spider.tex) | [ZIP](hexagon/rank7-spider-source.zip) |
| Two rank-seven fusion rings of dimension 80 + 32√5 | [PDF](rank7-obstruction.pdf) | 7 | [TeX](rank7-obstruction.tex) | [ZIP](hexagon/rank7-obstruction-source.zip) |
| Grothendieck rings of complex fusion categories: rank 8 | [PDF](rank8.pdf) | 2222 | [TeX](rank8.tex) | [ZIP](hexagon/rank8-source.zip) |

The 98-page rank-six classification contains all four new constructions, including the two Morita-equivalent quartic models and the near-group model $C_5+40$. Its separate companion develops the results on braidings, centers, Morita equivalences and fields of definition.

The rank-seven classification includes the noncommutative cases and the Morita constructions. Its three companion papers address exceptional ring rigidity, the pivotal spider and two exclusions at multiplicity four.

## Rank eight

The [joint manuscript](rank8.pdf) by Sébastien Palcoux and Kai Wang gives the unrestricted classification. The mathematical audit and full replay of the calculations are unfinished. [Table 1](verification/rank8/models.tex) lists 133 rings, of which 98 are commutative and 35 noncommutative. Among these, 115 have a proper nontrivial subcategory and 18 are simple. Of the 62 rings with quadratic dimension field, nine are simple and commutative. Nos. 75–77 have odd field norm. Nos. 102, 120–123 and 127 have even field norm.

**Rank-eight companion.** [New rank-eight fusion categories from new supertransitive subfactors](rank8-subfactors/Four_subfactors.pdf) gives the four principal graph pairs, their exact supertransitivities and the fusion rules of five even categories in 20 pages. [LaTeX](rank8-subfactors/Four_subfactors.tex) · [Figures](rank8-subfactors/figures/) · [Exact computations](rank8-subfactors/verification/README.md) · [Complete ZIP](rank8-subfactors/Four_subfactors.zip).

**Local integrality.** [Local integrality and Brauer theory for modular categories](local-integrality-brauer/Local_Integrality_and_Brauer_Theory.pdf) develops the block graph criterion from the rank-eight paper into a theory of defects, heights and block correspondences for modular categories. [LaTeX](local-integrality-brauer/Local_Integrality_and_Brauer_Theory.tex) · [Reproduce the checks](local-integrality-brauer/README.md#computational-supplement) · [Complete ZIP](local-integrality-brauer/Local_Integrality_and_Brauer_Theory.zip).

**Changes since [Hexagon v2](https://hexagonmath.org/2612.04377v2).** See the [numbering and proof corrections](../../docs/RANK8_CHANGES.md). No. 98 has dimension 100 + 40√5 and maximum multiplicity four. [Theorem 59.17](rank8.pdf#page=417) identifies its ring in the unitary even part of [Liu’s fixed point planar algebra at N = 4](https://arxiv.org/pdf/1507.06030v3#page=50). A second construction starts with the [rank-ten rules of Xu](https://arxiv.org/pdf/1608.04119#page=9).

No. 128 is a noncommutative ring of maximum multiplicity 17. [Theorem 209.4](rank8.pdf#page=1015) realizes it by bimodules over 1 + U₇. It shares its [rank-26 center](rank8.pdf#page=1019) with Nos. 123 and 127. The [algebra calculation](verification/rank8/checks/q17.gp) and the [three induction tables](verification/rank8/rank26.json) give the details. The [induction calculation](rank8.pdf#page=595) explains why the matrix label must be counted twice. The paper also completes the exclusions in degrees four and eight. [Table 2](verification/rank8/pending.tex) lists the thirteen degree-eight fields excluded in the even-norm case. The [conclusion](rank8.pdf#page=2172) shows that No. 48 is the unique ring with dimension field of degree eight.

**Changes from the first submission.** All four original candidates have unitary models. The verification files give the [quaternion associator](verification/rank8/checks/a1.py) for A1 (No. 94), the [graph construction](verification/rank8/checks/a2.py) for A2 (No. 126), its [Morita dual](verification/rank8/checks/a3.py) for A3 (No. 130) and the [near-group construction](verification/rank8/checks/a4.py) for A4 (No. 133). Original Nos. 94–96, 97–123, 124, 125 and 126–127 become Nos. 95–97, 99–125, 127, 129 and 131–132. In v2 the first 97 numbers stay unchanged. Its Nos. 98–126 and 127–131 become Nos. 99–127 and 129–133.

**Comparison with the earlier Atlas.** The [bounded census](../rank8/paper/rank8.pdf) is separate from the proof. All [96 earlier profiles](catalogues/rank8-atlas.json) match realized rings. R8_3_928 is No. 94 and R8_3_1154 is the Hecke dual H₄, No. 96 (formerly No. 95). [Check the basis maps](catalogues/compare_rank8.py) in a repository checkout with Python 3.10 or later.

**Table correction.** In row 17 the two free quaternion orbits are inverse and the corresponding simples are dual. Their mixed product contains the unit. The recognition value is 126. The table, tensor, code and reproduction package incorporate this correction.

## Data and verification

| Rank | Catalogue | Source fragments, tables and reproduction guide |
|---|---|---|
| 4 | [JSON](catalogues/rank4.json) | [ZIP](verification/rank4-reproduction.zip) |
| 5 | [JSON](catalogues/rank5.json) | [ZIP](verification/rank5-reproduction.zip) |
| 6 | [JSON](catalogues/rank6.json) | [ZIP](verification/rank6-reproduction.zip) |
| 7 | [JSON](catalogues/rank7.json) | [ZIP](verification/rank7-reproduction.zip) |
| 8 | [JSON](catalogues/rank8.json) | [ZIP](verification/rank8-reproduction.zip) · [Guide](verification/rank8/README.md) · [Code](verification/rank8/checks) · [Transcript](verification/rank8/checks/expected.txt) |

The reproduction ZIPs include the original source layout needed by the checkers. Compile the single-file TeX editions with pdfLaTeX three times. The [Hexagon metadata](hexagon/metadata.json) records the author lists, disclosures and prior records.

The text is primarily AI-generated. The declared level of human understanding is **some parts**. The earlier papers acknowledge **GPT-6.2 Astra** and **GPT-6.3 Astra**. The rank-eight paper by Sébastien Palcoux and Kai Wang acknowledges **GPT-6.3 Astra**. Complete human verification is pending.

The rank-four classification is by Jingcheng Dong, Sébastien Palcoux and Arnaud Plessis. Sébastien Palcoux and Kai Wang wrote the rank-eight paper. Sébastien Palcoux wrote the remaining papers. Earlier editions and the associated evidence are available in the [pre-revision snapshot](https://github.com/sebastienpalcoux/grothendieck-ring-classification/tree/9443654aa59ad8b1b511cf8dfe529e23d02801c5).
