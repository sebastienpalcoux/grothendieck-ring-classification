# Revised classification manuscripts

The six classification papers in ranks two through seven give 2, 5, 15, 17, 61 and 33 Grothendieck rings, respectively. Each of the rank-two through rank-five classification proofs can be read by hand. The rank-six and rank-seven proofs use the finite exact calculations in the reproduction packages.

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
| Grothendieck rings of complex fusion categories: rank 8 | [PDF](rank8.pdf) | 1312 | [TeX](rank8.tex) | [ZIP](hexagon/rank8-source.zip) |

The 98-page rank-six classification contains all four new constructions, including the two Morita-equivalent quartic models and the near-group model $C_5+40$. Its separate companion develops the results on braidings, centers, Morita equivalences and fields of definition.

The rank-seven classification includes the noncommutative cases and the Morita constructions. Its three companion papers address exceptional ring rigidity, the pivotal spider and two exclusions at multiplicity four.

## Rank eight

The [revised manuscript](rank8.pdf) published as [Hexagon 2612.04377v2](https://hexagonmath.org/2612.04377v2) proves finiteness for arbitrary fusion multiplicities. [Table 1](verification/rank8/models.tex) gives 131 realized rings, 97 commutative and 34 noncommutative. The classification is complete for all 114 nonsimple rings, including the 103 with a nonidentity invertible object, and for all 60 rings with quadratic dimension field. Of these 60, there are 50 nonsimple rings, one simple noncommutative ring (No. 90) and nine simple commutative rings (Nos. 75–77, 101, 119–122 and 126). [Table 2](verification/rank8/pending.tex) describes the remaining simple commutative cases of even field norm in degrees four and eight.

**Changes from the first submission.** All four original candidates have unitary models. The verification files give the [quaternion associator](verification/rank8/checks/a1.py) for A1 (No. 94), the [graph construction](verification/rank8/checks/a2.py) for A2 (No. 125), its [Morita dual](verification/rank8/checks/a3.py) for A3 (No. 128) and the [near-group construction](verification/rank8/checks/a4.py) for A4 (No. 131). Original Nos. 94–123, 124–125 and 126–127 become Nos. 95–124, 126–127 and 129–130, respectively.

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

The text is primarily AI-generated. The declared level of human understanding is **some parts**. The earlier papers acknowledge **GPT-6.2 Astra** and **GPT-6.3 Astra**. The rank-eight paper acknowledges **GPT-6.3 Astra**. Complete human verification is pending.

The rank-four classification is by Jingcheng Dong, Sébastien Palcoux and Arnaud Plessis. The other papers in this directory are by Sébastien Palcoux. Earlier editions and the associated evidence are available in the [pre-revision snapshot](https://github.com/sebastienpalcoux/grothendieck-ring-classification/tree/9443654aa59ad8b1b511cf8dfe529e23d02801c5).
