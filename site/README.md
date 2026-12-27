# Fusion & Grothendieck Ring Atlas

[Explore the public Atlas](https://sebastienpalcoux.github.io/grothendieck-ring-classification/) · [Theory and definitions](dist/theory.html) · [Current manuscripts](../manuscripts/README.md)

**Complete census directory.** Every one of the **1,434,042** released census rings at ranks 3–12 has an individual record. The **3,464** detailed profiles comprise 3,460 census classes, two rank-two realizations and the two rank-six models above the census cutoff. [Coverage, exact basis maps, structural filters and deployment checks](FULL_CENSUS.md).

> **AI-generated research · independent verification pending.** Automated checks and agent audits establish only their stated scope. Independent human verification and formalization remain pending.

## Browse the mathematics

The [revised classification papers](../manuscripts/revised/README.md) give 267 based rings in ranks 2–8 without a multiplicity bound. The [rank-six classification](../manuscripts/revised/rank6.pdf) contains all 61 rings and all four new constructions in 95 pages. The [companion](../manuscripts/revised/rank6-companion.pdf) treats braidings, Morita equivalences and arithmetic. The [rank-seven classification](../manuscripts/revised/rank7.pdf) gives 33 rings, including three noncommutative cases.

The Atlas indexes 28 rank-seven models through multiplicity five. [Download the complete rank-seven catalogue](../manuscripts/revised/catalogues/rank7.json) for all 33 multiplication tables. The [project overview](../README.md#census-and-open-cases) lists the census cutoffs and outcomes by rank.

All ranks through twelve use the same [record directory](https://sebastienpalcoux.github.io/grothendieck-ring-classification/records.html), model catalogue, manuscript shelf and [open-case list](https://sebastienpalcoux.github.io/grothendieck-ring-classification/unresolved.html). Choose the full census or detailed profiles. Records are ordered by rank, exact multiplicity and identifier; the directory shows 24 per page and loads tensors only on request.

The shared selectors cover integral, weakly integral, simple, perfect, pointed, commutative, self-dual and multiplicity-free rings. Their flags cover the entire census and are derived from exact tensors. The [theory page](dist/theory.html) states definitions and mainstream references. Aggregate count tables retain their full recorded populations. Missing detailed documentation never means unresolved categorification.

A case page presents its current categorical status, precise research scope, invariants and one fusion matrix at a time. Every tensor is downloadable as a Python list; the convention is `N[i][j][k] = [X_i X_j:X_k]`, with unit `X_0`. Model existence means at least one categorification, not a classification of associators.

The only open case in the released census is [R9_2_137](https://sebastienpalcoux.github.io/grothendieck-ring-classification/case.html?id=R9_2_137). [Download its tensor](dist/downloads/census-open-cases.py). In rank eight, [the revised paper](../manuscripts/revised/rank8.pdf) realizes R8_3_928 as the quaternion ring (No. 94) and R8_3_1154 as the Hecke dual H₄ (No. 96). The [Atlas update](rank8_models.py) verifies 96 basis maps and preserves the original census tensors. The [full tables](../manuscripts/revised/catalogues/rank8.json) give 134 models, including 38 above the census cutoff. No. 98 has dimension 100 + 40√5 and maximum multiplicity four. [Theorem 59.17](../manuscripts/revised/rank8.pdf#page=425) identifies its ring in the unitary even part of [Liu’s fixed point planar algebra at N = 4](https://arxiv.org/pdf/1507.06030v3#page=50). A second construction starts with the [rank-ten rules of Xu](https://arxiv.org/pdf/1608.04119#page=9).

The [subfactor gallery](https://sebastienpalcoux.github.io/grothendieck-ring-classification/constructions.html#seven-subfactors) displays both graphs for seven inclusions. The eight model entries link to their construction theorems, the [ring identifications](../manuscripts/revised/rank8.pdf#page=929) and the verification programs. The [Morita comparison](../manuscripts/revised/rank8-subfactors/Seven_subfactors.pdf#page=28) gives two triples and two singletons among the eight models.

No. 129 is a noncommutative ring of maximum multiplicity 17. [Theorem 7.1(b) of the subfactor paper](../manuscripts/revised/rank8-subfactors/Seven_subfactors.pdf#page=17) constructs the bimodules over 1 + U₇. [Theorem 209.2](../manuscripts/revised/rank8.pdf#page=1011) identifies the ring, and [Theorem 210.1](../manuscripts/revised/rank8.pdf#page=1011) determines the rank-26 center shared with Nos. 124 and 128. See the [algebra calculation](../manuscripts/revised/rank8-subfactors/verification/q17.gp), [graph comparisons](../manuscripts/revised/verification/rank8/evenparts/README.md) and [three induction tables](../manuscripts/revised/verification/rank8/rank26.json). The [induction calculation](../manuscripts/revised/rank8.pdf#page=599) explains why the matrix label occurs twice.

The [rank-six book](../manuscripts/rank6.pdf) gives unitary models for R6_4_155, R6_8_1660 and R8_3_941. Pivotal conjugation parity and the necessary indicator equations exclude R8_3_1768 in general. The [earlier frontier study](../evidence/frontier/README.md) excludes three center patterns for R8_3_928 and the positive Tambara–Yamagami branch for R9_2_137. Its 28 finite checks passed.

The earlier positive center analysis for R8_3_928 led to rank-20 modular data agreeing with [Anyon Atlas B20-02148](https://anyonatlas.org/data/B20-02148). The [unitary associator certificate](../manuscripts/revised/verification/rank8/checks/a1.py) now supplies an independent construction of the ring.

[No. 103](https://sebastienpalcoux.github.io/grothendieck-ring-classification/?ring=Rank8-H40) is the rank-eight model over Fibonacci and semion. Its [construction](https://sebastienpalcoux.github.io/grothendieck-ring-classification/constructions.html#Rank8-H40), [proof](../manuscripts/revised/rank8.pdf#page=292) and [coefficient check](../manuscripts/revised/verification/rank8/checks/he40.py) refer to the same tensor. The [proof index](../manuscripts/revised/verification/rank8/PROOFS.md) relates the 134 rows to their numbers in v3. The 96 census profiles retain their basis maps.

**Reading the data.** The [rank-eight update](dist/data/rank8_models.json) gives current records for the quaternion ring and H₄, plus all 38 higher-multiplicity models. Earlier numeric identifiers for supplementary models are stable. The `number` field gives the current row in Table 1. The original status files, including `categorification_scope.json` and `dist/data/unresolved_cases.json`, remain inputs to the [catalogue](dist/catalogue.js). Use the [current census guide](FULL_CENSUS.md) for the combined records and basis conventions.

The [“New” constructions catalogue](https://sebastienpalcoux.github.io/grothendieck-ring-classification/constructions.html) collects the project’s documented shortlist, ordered by rank, multiplicity and identifier. “New” means only that a specific construction has not, to our knowledge, been explicitly recorded in the literature; it does not claim novelty up to tensor equivalence or exoticness. Each entry credits its known ingredients and links to its construction proof and complete case record.

## Build and verify

The [rank-seven correction](../manuscripts/rank7/papers/inversion_orbifold_model.tex)
keeps both excluded profiles and their original downloads. Run
`python3 site/rank7_correction.py --check` after restoring the pinned data to
check the two profile basis maps, proof links, scope and census summary binding.
To regenerate those profiles after updating the ledger and the all-rank
summary, omit `--check` and refresh the property bindings and census index.

The [current research status](../docs/RESEARCH_STATUS.md) and [verification guide](../docs/VERIFY.md) give the accepted source bindings and replay commands. After selecting that publication and generating its data, consolidate the reader presentation and version the local assets:

```bash
python3 -B site/current_presentation.py
python3 -B site/rank8_models.py --check
python3 -B site/version_catalogue.py
python3 -B site/build_full_census.py
python3 -B site/version_assets.py
```

`current_presentation.py` is also called by `build_snapshot.py`. Run it after any retained historical synchronizer: it applies the current manuscript results while preserving the original ledgers. The [current edition checksums](../data/manuscript_editions/revised-series/receipt.json) and [manuscript metadata](../manuscripts/revised/hexagon/metadata.json) identify the revised papers. The [earlier publication manifest](../data/current_publication_revision.json) records the previous edition. The current [rank-six replay](../supplements/rank6/merged/README.md) accompanies the merged book. The stable download `Fusion-Ring-Frontier-Proofs-and-Checks.zip` preserves the earlier frontier checks.

`dist/data/constructions.json` curates the construction examples. After updating it or the linked catalogue records, run `python3 site/build_constructions.py` from the repository root. The `--check` mode checks accepted model status, tensor-bound property flags, proof-source paths and the generated HTML. All entries remain readable without JavaScript; the shared filters are an enhancement.

For the local viewer:

```bash
python3 site/build_full_census.py
python3 site/version_assets.py
cd site
npm run check
npm run dev
```

The complete-census builder needs a C++17 compiler and Boost headers. Its pinned source downloads are cached; it indexes existing data without running an enumeration. `npm run census:check` independently roundtrips every source tensor and checks sampled properties and browser data queries. [Full design and checks](FULL_CENSUS.md).

`build_ring_properties.py` recomputes exact property flags after catalogue sources change. `check_cases.py`, the high-rank checks and `smoke_test.py` validate tensors, counts, source bindings and current PDF copies. `verify_current_publication.py` also validates the accepted research transitions; historical replays remain separately scoped.

## Publication

The GitHub Pages workflow restores checksummed payloads, runs the publication checks and deploys `site/dist/` to the public Atlas. Relative links work under the project path. The former private Atlas is not a publication target.

| Path | Contents |
|---|---|
| `dist/index.html`, `app.js` | Shared explorer, counts, model catalogue and manuscript shelf. |
| `dist/catalogue.js`, `records.html` | Common record loading and ordered filters for all ranks. |
| `dist/census.js`, `census.css`, `data/full-census/` | Complete census browsing, exact filters, bounded tensor chunks and individual profile loading. |
| `dist/case.html`, `cases.js` | Case status, research, fusion matrices and curated sources. |
| `dist/constructions.html`, `constructions.js`, `constructions.css` | Curated construction examples, their limited novelty scope, and filters. |
| `dist/unresolved.html` | Current open cases with shareable rank and multiplicity filters. |
| `dist/review.html`, `theory.html` | Research scope, definitions and references. |
| `dist/data/`, `dist/papers/`, `dist/downloads/` | Exact records, canonical manuscripts and verification materials. |

## Rank-twelve extension

Run `python tools/sync_rank12_publication.py`, `python site/build_ring_properties.py`, and `python site/build_constructions.py` after selecting the canonical rank-twelve PDF. The standard shared catalogue integrates `rank12_m1.json` alongside the other ranks; there is no separate rank-twelve interface. `python site/check_rank12.py` validates all 632 records and the complete proof archive. Status `pseudo_unitarily_realized` is a realized complex ring with a pseudo-unitary model, with unitarity unproved. It belongs to all-realizations filters but not unitary-only filters.

After rebuilding case data and exact flags, run `python site/version_catalogue.py` before publication. It versions all mutually bound JSON fetches together, then versions the catalogue asset in every shared page. CI checks this fingerprint to prevent stale mixed snapshots.

Publication helpers have [explicit version bindings](../evidence/frontier/publication_replacements.json), with their original implementations preserved as proof-checkpoint inputs. Updating display metadata does not change the frozen categorical decisions or mathematical checks.
