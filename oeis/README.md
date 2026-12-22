# Proposed OEIS exports

**Rank eight.** All 3,527 rings at exact multiplicity three are decided, with 3,508 exclusions and 19 unitary realizations. [R8_3_928](https://sebastienpalcoux.github.io/grothendieck-ring-classification/case.html?id=R8_3_928) is the quaternion ring (No. 94) and [R8_3_1154](https://sebastienpalcoux.github.io/grothendieck-ring-classification/case.html?id=R8_3_1154) is the Hecke dual H₄ (No. 96). The [96 basis maps](../manuscripts/revised/catalogues/rank8-atlas.json) identify all realized census profiles through multiplicity three. The [complete rank-eight catalogue](../manuscripts/revised/catalogues/rank8.json) gives 48, 29, 19 and 6 rings at exact multiplicities 1, 2, 3 and 4, respectively. The largest multiplicity is 42.

The rank-seven multiplicity-five continuation addresses all 5,805 supplied exact-multiplicity-five rings: 5,804 general exclusions, 1 realization and 0 unresolved cases. The classification of the supplied census is complete through multiplicity 5. The new realization R7_5_5678 is Rep(AGL(1,7)).

These are local **draft data files**, not OEIS submissions or assigned
sequence numbers. A term counts the rank-`r` based fusion rings of **exact**
multiplicity `m` with at least one fusion-category realization over ℂ.

| Draft | Complete classification range | Terms |
|---|---:|---:|
| [Rank four realized](draft_rank4_realized.txt) | Unrestricted; file displays 1–128 | 128 |
| [Rank five realized](draft_rank5_realized.txt) | Unrestricted, file displays 1–20 | 20 |

Generate from the exact status partitions with
`python3 tools/export_oeis_drafts.py`. Every exported band has zero unresolved
and zero unassessed rings; rank-five multiplicities 18–20 are included with general exclusion certificates.

The [rank-six classification](../manuscripts/revised/rank6.pdf) gives 61 rings, with 59 through multiplicity nine and two above it. The rank-six census value a(9)=8809 counts all based rings regardless of
categorifiability. The exporter proposes only the rank-four and rank-five
drafts above; no incomplete band is an exact sequence term.
The unrestricted rank-four theorem gives the sequence
**9, 3, 2, 0, 0, 1, 0, 0, …**, with every term after multiplicity six zero.
Its file retains 128 explicit terms to match the separate census export.
The [rank-five proof](../manuscripts/revised/rank5.pdf) establishes the bound of four on the maximum multiplicity. The draft keeps the original 20 entries.

Before proposing any entry, search the live OEIS for duplicates and check
its indexing, references and submission rules. Link both the mathematical
manuscripts and their pinned census source. Publication and editorial
acceptance are separate from the calculations stored here.
