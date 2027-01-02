# Manuscripts

The [revised series](revised/README.md) classifies **267 based rings in ranks two through eight**. It uses two independent papers on [local integrality](revised/local-integrality-brauer/Local_Integrality_and_Brauer_Theory.pdf) and [subfactors](revised/rank8-subfactors/Seven_subfactors.pdf). Follow the [verification guides](revised/README.md#data-and-verification) for the code, certificates and comparison tables.

The [rank-seven proof](revised/rank7-v4.pdf) uses Frobenius divisibility. Its [concordance](revised/verification/rank7-v4/concordance.tsv) compares the new numbering with the [193-page edition](revised/rank7.pdf) cited in rank eight.

The [rank-eight paper](revised/rank8.pdf) by Sébastien Palcoux and Kai Wang gives 134 rings, of which 18 are simple. [No. 103](https://sebastienpalcoux.github.io/grothendieck-ring-classification/?ring=Rank8-H40) has two regular orbits over Fibonacci and semion. The [proof index](revised/verification/rank8/PROOFS.md) connects every row to its construction.

**Only R9_2_137 remains open in the bounded census.** In rank eight, R8_3_928 is the quaternion ring (No. 94), and R8_3_1154 is the Hecke dual H₄ (formerly No. 95, now No. 96). See the [96 basis maps](revised/catalogues/rank8-atlas.json) and [current research status](../docs/RESEARCH_STATUS.md).

> **AI-generated research. Independent human verification is pending.** Exact checks establish only their stated computational scope.

The following inventory lists the atlas manuscripts once, in rank order. Counts refer to based rings admitting at least one model, not to inequivalent associators.

| Manuscript | PDF | Source | Pages |
|---|---|---|---:|
| Rank two | [PDF](revised/rank2.pdf) | [TeX](revised/rank2.tex) | 2 |
| Rank three | [PDF](revised/rank3.pdf) | [TeX](revised/rank3.tex) | 4 |
| Rank four | [PDF](revised/rank4.pdf) | [TeX](revised/rank4.tex) | 12 |
| Rank five | [PDF](revised/rank5.pdf) | [TeX](revised/rank5.tex) | 29 |
| Rank six | [PDF](revised/rank6.pdf) | [TeX](revised/rank6.tex) | 95 |
| Rank seven | [PDF](revised/rank7-v4.pdf) | [TeX](revised/rank7-v4.tex) | 156 |
| Rank eight, arbitrary multiplicities | [PDF](revised/rank8.pdf) | [TeX](revised/rank8.tex) | 2207 |
| Rank eight, earlier bounded census | [PDF](rank8/paper/rank8.pdf) | [TeX](rank8/paper/rank8.tex) | 153 |
| Rank-nine and rank-ten multiplicity-one classification | [PDF](../publications/rank9-rank10/paper/rank9-rank10.pdf) | [TeX](../publications/rank9-rank10/paper/rank9-rank10.tex) | 35 |
| Rank-nine multiplicity-two classification | [PDF](../publications/rank9-m2/paper/rank9-m2.pdf) | [TeX](../publications/rank9-m2/paper/rank9-m2.tex) | 57 |
| Rank-eleven multiplicity-one classification | [PDF](../publications/rank11/paper/rank11.pdf) | [TeX](../publications/rank11/paper/rank11.tex) | 18 |
| Rank twelve, multiplicity one | [PDF](../publications/rank12/paper/rank12.pdf) | [TeX](../publications/rank12/paper/rank12.tex) | 7 |

The historical [page inventory](../data/current_manuscript_page_counts.json) and [publication manifest](../data/current_publication_revision.json) document earlier atlas editions. The [companion papers and their sources](revised/README.md) accompany the revised series.

## Earlier rank-six versions

The [published sphericality paper](rank6/sphericality/Sphericality_in_Rank_Six.pdf), its [source](rank6/sphericality/Sphericality_in_Rank_Six.tex), and [arithmetic checks](../supplements/rank6/sphericality/README.md) are retained. Its entire proof is incorporated in the merged book. See [rank six v3](https://hexagonmath.org/2611.01078v3) for the earlier Hexagon text.

The [180-page bounded census manuscript](rank6/papers/manuscript.pdf) and its [verification guide](rank6/papers/verification_guide.pdf) are historical evidence; their former open-case counts are superseded by the merged classification. These earlier versions are excluded from the current-manuscript page total.

## Rank-four source repository and earlier pivotal paper

The journal manuscript is maintained in the [dedicated repository](https://github.com/sebastienpalcoux/fusion-categories-rank-four). The [revised series edition](rank4/README.md) retains all three authors and gives a shorter proof. The [earlier source identities](hexagon/rank4-source-identities.json) record the preceding publication snapshot.

### Earlier pivotal paper

Jingcheng Dong, Sébastien Palcoux and Arnaud Plessis,
[*Classifying Grothendieck rings of pivotal fusion categories of rank four*](https://github.com/sebastienpalcoux/pivotal-fusion-categories-rank-four/blob/main/manuscript.pdf):
the authors' revision of 9 November 2026 ·
[TeX](https://github.com/sebastienpalcoux/pivotal-fusion-categories-rank-four/blob/main/manuscript.tex) ·
[Code, data and certificates](https://github.com/sebastienpalcoux/pivotal-fusion-categories-rank-four) ·
[arXiv record](https://arxiv.org/abs/2609.33272).
This paper assumes pivotality and is separate from the atlas manuscripts
counted above. Its finite verification covers **8,977 rings: 8,962 exclusions
and 15 models**.

## Scope

The series gives unrestricted classifications in ranks 2–8. The rank-six historical census through multiplicity nine has 59 models and no open cases; the complete list adds models at multiplicities sixteen and forty. The historical rank-seven and rank-eight censuses go through multiplicities five and three, respectively. All 4,500 rank-eight inputs are decided, with 4,404 exclusions and 96 unitary realizations. Rank nine through multiplicity two has 2,148 general exclusions, 76 unitary models and one unresolved case. Ranks 10–12 at multiplicity one have no unresolved cases; R12_1_623 has a complex/pseudo-unitary model with unitarity unproved.

[Current proofs and exact replay](../docs/VERIFY.md) · [All open cases](https://sebastienpalcoux.github.io/grothendieck-ring-classification/unresolved.html)
