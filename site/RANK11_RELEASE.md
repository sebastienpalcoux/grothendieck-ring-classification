# Rank-eleven publication

The canonical classification package is `evidence/rank11_m1_20261023/`.
Its 182 source-bound ledger entries give 155 general complex exclusions and
27 unitary realizations, with no unresolved cases. Physical line identifiers,
original basis order and both tensor hashes are unchanged.

The rank-eleven paper is [available as a PDF](../publications/rank11/paper/rank11.pdf) with its self-contained TeX source. The [publication manifest](../data/current_publication_revision.json) and [page inventory](../data/current_manuscript_page_counts.json) preserve that edition. The [rank-eight revision](../manuscripts/revised/rank8.pdf) settles two of that edition’s three open cases by the quaternion ring R8_3_928 (No. 94) and the Hecke dual R8_3_1154 (No. 96). The only [open census case](https://sebastienpalcoux.github.io/grothendieck-ring-classification/unresolved.html) is R9_2_137. The rank-eleven counts are unchanged.

Run additive builders last when rebuilding older snapshots, because the
historical tensor exporter prunes files outside its original inventory:

```bash
python3 site/build_rank9_10.py
python3 site/build_rank11.py
python3 site/check_rank9_10.py
python3 site/check_rank11.py
python3 -O site/check_rank11.py
node site/check_cases.mjs
```

The rank-eleven builder verifies every full tensor against the original hash,
all fusion axioms, the exact classification partition and every evidence path.
The checker verifies all 182 downloads, all linked proof hashes and every ZIP
member. The UI checker covers all 182 case renderings, the 182-ring fusion view,
27-model Grothendieck view, ordered pagination and status/search filters.

Rank eleven uses the same atlas table, model catalogue, manuscript shelf and
`records.html` case directory as every other rank. There is no separate
rank-eleven navigation item or front-page release panel. Previously shared
rank-eleven directory links redirect to the common directory with rank 11
selected. Source payloads remain independently checksummed.

Current findings precede invariants and fusion data. Research records and the
grouped, searchable evidence catalogue remain folded by default. Earlier
updates are retained behind expandable sections. No rank-ten status changes
are part of this publication.

The complete mathematical replay, independently of the UI, is:

```bash
cd evidence/rank11_m1_20261023
python3 -m pip install -r requirements.txt
python3 work/rank11/replay_all.py
```

Both ordinary and optimized Python cover all 25 accepted verification stages.
The archived receipts retain the research-stage context; publication changes
the report disclosure and reader projections, leaving decisions and proof
implementations unchanged. Exact automated checks do not replace independent
human mathematical review.
