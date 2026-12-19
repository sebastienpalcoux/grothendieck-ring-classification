# Proposed OEIS exports

**Rank eight.** The census at exact multiplicity three contains 3,527 rings. There are 3,508 general exclusions and 18 unitary models. [Theorem 26.1](../manuscripts/revised/rank8.pdf#page=193) identifies [R8_3_1154](https://sebastienpalcoux.github.io/grothendieck-ring-classification/case.html?id=R8_3_1154) with the Hecke dual H₄ (Table 1, row 95), which admits a [unitary realization](../docs/RESEARCH_STATUS.md#r8_3_1154-is-realized). Only [R8_3_928](https://sebastienpalcoux.github.io/grothendieck-ring-classification/case.html?id=R8_3_928) remains open. The number of realized rings at multiplicity three is therefore at least 18. The [census comparison](../manuscripts/revised/catalogues/rank8-atlas.json) gives the basis maps. No exact term for this band is proposed.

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
