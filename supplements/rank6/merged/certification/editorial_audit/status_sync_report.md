# Current-publication synchronization audit — merged rank-six edition

## Outcome

The current repository and website surfaces now publish the merged rank-six classification as **61 based rings, with no rank-six unresolved case**. The three formerly open cases R6_4_155, R6_8_1660 and R8_3_941 are recorded as unitarily realized, with theorem references in the canonical single TeX manuscript. The remaining general existence questions are exactly R8_3_928, R8_3_1154 and R9_2_137.

The canonical files were supplied and finalized by the root agent. This synchronization did not edit their mathematical content or PDF bytes:

| File | Bytes | SHA-256 |
|---|---:|---|
| `manuscripts/rank6.tex` | 2,342,987 | `9e8c2348c2770981ff7b2342354bfbc0b5f0d31b9a3cf74b6b768c814b064ce8` |
| `manuscripts/rank6.pdf` | 4,528,670 | `db2f12aa6328d1c26d407c9bada698565b994784b6fec6fc31f02c2fee88d725` |

The PDF has **612 pages**. The current eleven mathematical manuscripts total **1,100 pages**. The separate twelve-page October frontier report is explicitly described as retained historical context; including it gives 1,112 pages. Superseded rank-six manuscript/guide records are preserved under historical document inventories and are not double counted. The rank-six computational package is pinned to `15beb1bf74e8299faa4e173536c512c715ae1623`, as extracted from the actual manuscript links.

## Counts and scope

The historical rank-six census through multiplicity nine remains exactly 25,421 rings: **25,362 excluded, 59 realized, zero unresolved**. The global classification additionally includes one model each at multiplicities sixteen and forty. Exact rank-six realized counts are:

| Multiplicity | Realized rings |
|---:|---:|
| 1 | 21 |
| 2 | 22 |
| 3 | 3 |
| 4 | 6 |
| 5 | 1 |
| 6 | 3 |
| 7 | 2 |
| 8 | 1 |
| 16 | 1 |
| 40 | 1 |

Rank eight through multiplicity three now has 4,404 exclusions, 94 unitary models and two unresolved cases. At exact multiplicity three these are 3,508 exclusions, 17 unitary models and two unresolved cases. All other rank/multiplicity classification rows are preserved.

The bounded all-rank census remains **1,434,042** classes. Its current partition is **1,433,506 excluded + 531 unitarily realized + one other realized + one pseudo-unitary with unitarity unproved + three unresolved**. Thus 533 census classes are modeled. The detailed website has 3,464 profiles, of which 3,460 identify census classes; two rank-two models and the two additional rank-six models are outside those finite-census totals. There are 537 modeled profiles across the complete detailed catalogue.

`Half-E6-m16` is expressly a website identifier with `atlas_id: null`; `C5+40` is the ring name. Neither is assigned an invented multiplicity-nine census number. Both have exact source tensors, structural-property certificates, downloadable tensors and working case routes. The two former rank-six case tensors were checked coefficient by coefficient against the merged registry using explicit unit-fixing basis maps.

## Preserved provenance

The dated mathematical ledgers, old census tensors, frozen proof certificates and old payload parts were not rewritten. Current publication changes are registered in:

- `data/rank6_merged_revision.json` — explicit accepted-status overlay and canonical manuscript/model bindings.
- `data/manuscript_editions/2026-12-03/status_receipt.json` — current before/after identities.
- `data/manuscript_editions/2026-12-03/prior/` — exact archived predecessor reader surfaces.
- `data/rank6_model_basis_maps.json` — the two former rank-six source-basis identifications.
- `data/rank6_additional_model_properties.json` — exact symbolic certificates for the two new out-of-census models.

Existing compact JSON serialization was restored; the initial reformatting added approximately 5.6 MB of unnecessary whitespace, which has been removed. The predecessor bytes of root-owned `supplements/rank6/README.md`, `manuscripts/README.md` and `manuscripts/hexagon/README.md` were read from Git rather than archiving their already-edited contents. The new rank-eight README is recorded as an addition.

The current full exact property download has a successor entry in `data/large_files_manifest.json`, using new parts under `data/payloads/rank6_merged_20261203_ring_properties/`. All old parts remain untouched, and every other manifest entry is checked for equality with the archived manifest. All 3,462 inherited exact-property records are preserved; only the two additional ring records are added.

## Current publication maintenance

`site/rank6_edition.py` maintains the accepted successor. The finalization command is:

```bash
python site/rank6_edition.py --finalize-documents --check
```

It reads the actual source/PDF hashes, byte counts and PDF page count; checks the five new construction theorem labels; updates the model/edition manifests, current document manifests, reader inventories and website PDF; binds the new construction evidence to the exact TeX; refreshes the property download, catalogue versions, census fingerprint and rendered pages; and validates the current counts, original tensor identities, preserved other-rank rows and predecessor receipts.

After a later root-owned guide-only edit, a receipt refresh and metadata check suffice:

```bash
python - <<'PY'
import sys
sys.path.insert(0, 'site')
from rank6_edition import refresh_receipt, check
refresh_receipt()
print(check(exact=False))
PY
```

`build_snapshot.py`, `build_cases.py`, `build_realized.py`, the current frontier synchronization wrapper and the current publication verifier select this successor explicitly. They do not rerun old generators that would reopen the three completed cases. Frozen historical generators and their checks remain available in their preserved contexts.

For legacy build receipts expecting still older October hashes, the publication identity adapter runs the unchanged predecessor validators against a temporary view of authenticated archived reader files. It neither edits the working files nor weakens the old categorical-ledger checks. The current rank-nine check preserves its old rank-specific data while validating the new three-case global frontier.

## Website and guide corrections

The main README, current research/review/verification guides, current count tables, case inventory, website overview, review page, manuscript cards and construction catalogue now agree on the 61-ring result and three remaining questions. The rank-six title follows the rank-two–five series. The current manuscript link is always `manuscripts/rank6.tex` / `manuscripts/rank6.pdf`; published Hexagon 2611.01078 is explicitly unchanged.

The presentation separates the sharp post-classification bounds from ineffective arithmetic finiteness. It does not describe the sharp maximum dimension as an independent computer-free census cutoff.

The full-census builder excludes `Half-E6-m16` and `C5+40` from required census identifications, while keeping their detailed profiles. Corresponding Python/JavaScript checks now expect 3,464 profiles, 3,460 census bindings and three unresolved census classes. The census table explicitly reports an out-of-census multiplicity as such rather than inventing a total number of fusion rings there.

Two additional navigation issues were corrected: the case router now recognizes both new identifiers, and C5+40 is URL-encoded in construction links. Older higher-rank catalogue metadata can no longer overwrite the newer December current-publication identity during browser-side merging.

## Executed validation

The following checks passed during this synchronization:

- `python site/rank6_edition.py --finalize-documents --check` — actual canonical document identities, all current counts and mirrors, five added model tensor checks, two exact property-certificate recomputations, all inherited model records, all inherited structural flags, exact status deltas, unchanged unrelated rank rows and raw census rows, unchanged other payload entries, compressed property-download identities, and archived predecessor/current surface hashes.
- `python tools/verify_current_publication.py --metadata-only`.
- `python tools/verify_audit_revision.py --metadata-only`.
- `python site/build_snapshot.py --classification .`.
- `python site/build_cases.py --classification .`.
- `python site/build_realized.py --classification .`.
- `python site/build_constructions.py --check`.
- `python site/version_catalogue.py --check`.
- `node site/check_cases.mjs` — all 3,464 ordered case pages; 537 model profiles; three open cases; complete pagination, preserved evidence, routes and shared filters.
- `node site/check_rank9_m2.mjs` — current three-case inventory, unchanged rank-nine M1/M2 totals and ordered integration, and preservation of the newest publication identity.
- `node site/tests/check_constructions.mjs`.
- `node site/tests/check_properties.mjs`.
- `python -m unittest discover -s site/tests -v` — six presentation/structural tests.
- JavaScript syntax checks for the changed atlas/case/census sources; Python compilation of the changed maintenance scripts.
- Loading all seven current profile sources verifies 3,464 tensor/property bindings and 3,460 in-census profiles.

The final machine-readable current-publication result is `merge_round13/audit/status_final_validation.json`.

The full 1.4-million-record binary census reconstruction, browser rendering against that generated artifact, and the complete older high-rank proof-archive replays were not rerun in this sparse local checkout. They remain required by the existing Pages workflow; its current builders and explicit expected counts have been updated. No claim of a fresh full census enumeration or of a fresh independent categorical-proof verification is made by these publication checks.

## Handoff

No files were staged, committed or pushed by this agent. The root agent owns the new manuscript, core package, submission ZIPs, final certification report and GitHub publication. The current status work is ready for the root agent's final review and commit. If it edits a previously registered guide again, it should refresh the status receipt before running the publication gate.

The final document identities above include the root editor's alphabetical bibliography ordering and corrected bibliography bookmark. The canonical document and publication gates were refreshed after that editorial change; no mathematical statement, coefficient or proof-code input changed.
