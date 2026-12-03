# Rank-six website integration report

Date: 3 December 2026  
Working edition: `20261203b`  
Repository: `/workspace/scratch/7e472b032e32/repository`  
Owner: `/root/audit_classification`

## Outcome

Frontend integration is complete and frozen. The website supports `Half-E6-m16` and `C5+40` as individual model profiles outside the historical rank-six multiplicity-nine census. The current catalogue contains **3,464 distinct profiles, 537 model profiles and three unresolved cases**. The complete bounded census retains **1,434,042 rings and 3,460 exact profile bindings**; the two named rank-six models have null census bindings. Together with the two rank-two profiles, there are four profiles outside the bounded census.

The remaining unresolved identifiers are exactly `R8_3_928`, `R8_3_1154` and `R9_2_137`. The current rank-six presentation reports 61 based rings, including 59 within the historical census and the two further models at multiplicities 16 and 40.

This agent made no commit or push.

## Changes

1. **Named profile routes.** The common case router accepts the two new identifiers in both catalogue and full-census modes. Generated query links encode the plus in `C5+40` as `%2B`. Actual route handlers were exercised for both loading modes.
2. **Census identity.** The full-census directory now identifies census records with the actual census-ID parser. Its earlier `startsWith("C")` check would have mistaken `C5+40` for a census ID. Named model cards show their outside-census scope and do not offer a fictitious census binding or census-basis download.
3. **High multiplicity profile filters.** Profile and text searches can select the multiplicity-16 and multiplicity-40 models without being rejected by the finite census coverage guard. The finite census view still reports that these bands are outside its coverage instead of reporting a zero count.
4. **Atlas counts and manuscript identity.** The realized-count view selects the extra model rows, labels them outside the census, and links to profile mode. Its detail panel does not equate one realized model with one total fusion ring. The manuscript shelf links to the current canonical rank-six source and replay guide and reports unrestricted classification of 61 rings. New construction proof links use their current cited source.
5. **Publication metadata.** Merging the older higher-rank datasets preserves the 3 December current-publication identity and checksum. A regression test deliberately merges an older document manifest after the current one.
6. **Current and historical presentation.** The renderer tolerates the replacement of the old rank-six frontier table with a completed-classification section. Preserved frontier archives and old verification guides receive historical labels. The current presentation tests retain the older rendering regression and add the active December edition, idempotence, three-open-case scope, and canonical PDF page-count guards.
7. **Construction catalogue.** The generator derives rank and multiplicity from accepted model records, validates any explicit shortlist metadata, retains numeric ordering, handles named IDs, escapes HTML and encodes query links. It now generates 41 entries. Conditional scope paragraphs no longer introduce whitespace-only lines.

### Files changed by this agent

- `site/build_constructions.py`
- `site/dist/app.js`
- `site/dist/cases.js`
- `site/dist/catalogue.js`
- `site/dist/census.js`
- `site/dist/constructions.html` — regenerated after explicit parent authorization
- `site/check_cases.mjs`
- `site/check_rank9_m2.mjs`
- `site/check_full_census_browser.cjs`
- `site/tests/check_constructions.mjs`
- `site/tests/check_full_census.mjs`
- `site/tests/test_current_presentation.py`

Data, manuscript, receipt and other generator changes belong to the other agents. The final full-census build also updates the data fingerprint inside `site/dist/census.js`.

## Executed checks that passed

All commands below ran from the repository root unless explicitly shown otherwise.

| Command | Observed result |
| --- | --- |
| `python site/build_constructions.py` | Generated the 41-entry construction page. |
| `python site/build_constructions.py --check` | PASS: shortlist IDs, accepted models, tensor-bound exact flags, source files and generated output agree. |
| `node site/tests/check_constructions.mjs` | PASS: all 41 static case links; named-ID scope and `%2B` encoding; ordering, search, rank, multiplicity and property filters; fragment navigation; empty and static fallback behavior. |
| `node site/check_cases.mjs` | PASS: 3,464 ordered case pages, 537 models, three open cases; 235 tensor routes across the source collections and 556 preserved evidence records; source-history pagination; exact new routes; current manuscript links; absent legacy frontier table; count/profile scope; actual full-census directory code with small verified transport fixtures. |
| `node site/check_rank9_m2.mjs` | PASS: unchanged rank-nine/rank-ten counts and ordering, 3,464 profiles, 537 models, three open cases, preserved December publication identity including the deliberately stale merge. |
| `node site/tests/check_properties.mjs` | PASS: shared structural property filters, conjunctions, complements, reset and URL preservation across the three list integrations. |
| `python -m unittest discover -s site/tests -v` | PASS: all eight tests, including the retained legacy presentation test, the December presentation and idempotence test, the canonical rank-six page-count validation test, and five exact structural-property tests. |
| `node site/tests/check_full_census.mjs` | PASS against the rebuilt real census assets: 1,434,042 census records, 533 modeled census classes, three unresolved classes, 3,464 profile metadata records and 3,460 census bindings; property complements, pagination boundaries, identifier checks, sampled individual tensors, old profile aliases, the three changed realization bindings and both null-bound named profiles. |

The complete-census JavaScript test is a query and record-loading test. It does not independently rederive every tensor or every mathematical property. The full census build and Python full/property-sample validation were handled separately by the data agent.

The following syntax command also passed:

```bash
for source in site/dist/*.js site/check_cases.mjs site/check_rank9_m2.mjs site/check_full_census_browser.cjs site/tests/check_constructions.mjs site/tests/check_full_census.mjs; do node --check "$source" || exit; done
```

Whitespace validation passed after the generator repair:

```bash
git diff --check -- site/dist/*.js site/dist/constructions.html site/build_constructions.py site/check*.mjs site/check*.cjs site/tests
```

## Browser runtime limitation

The real-browser suite was attempted with:

```bash
BROWSER_EXECUTABLE=/usr/bin/chromium node site/check_full_census_browser.cjs --output-dir /workspace/scratch/7e472b032e32/audit_new/frontend_browser_20261203
```

It stopped at browser launch, before opening any page. `/usr/bin/chromium` is a wrapper, and its target `/usr/lib/chromium/chromium` is absent. The installed Playwright package also has no cached Chromium executable. A search of the runtime and normal browser-cache locations found no alternative installed binary.

The official installer was then attempted:

```bash
node "$CODEX_PRIMARY_RUNTIME_NODE_MODULES/playwright/cli.js" install chromium --only-shell
```

The download endpoint `cdn.playwright.dev` returned **HTTP 403, Site Unavailable**, and installation failed. No network-control workaround was attempted. **No browser assertions or viewport screenshots ran, and no browser PASS is claimed.** The attempted output directory contains no successful browser report.

The browser gate remains intact. Its updated cases cover `Half-E6-m16`, `C5%2B40`, outside-census profile filters at multiplicities 16 and 40, absence of fictitious census bindings, and the existing layout, pagination, downloads, corruption and coverage tests at widths 320, 390, 430, 768 and 1440 pixels. The parent plans to execute this gate through GitHub Actions after committing the integration.

## Freeze

No further frontend edits are pending. The data agent may refresh asset fingerprints and publication receipts after its final build and validation. This report distinguishes the passed data/DOM checks from the unexecuted real-browser assertions.
