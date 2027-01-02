# Verification

The [revised series](../manuscripts/revised/README.md#data-and-verification) covers ranks two through eight. The proofs in ranks two through five can be read by hand. Reproduction packages are available for ranks four through eight, including the exact calculations used in ranks six through eight.

## Independent papers

For [Local integrality](../manuscripts/revised/local-integrality-brauer/README.md) the programs and exact output are under [computations](../manuscripts/revised/local-integrality-brauer/computations/).

For the [seven subfactors](../manuscripts/revised/rank8-subfactors/README.md), follow the [verification guide](../manuscripts/revised/rank8-subfactors/verification/README.md). The four path calculations and three Q-systems give fourteen graphs and eight rank-eight multiplication tables. Figures 3 and 7, for instance, exhibit the three Morita-equivalent models with rings 𝒮₁, 𝒮₅ and 𝒮₃.

The [identification checks](../manuscripts/revised/verification/rank8/evenparts/README.md) compare these tables with the rank-eight proof. They include the two orders of multiplication for No. 129, the three inductions and the common center. Follow the directory layout in that guide to run the checks across both papers.

## Rank seven

The [156-page proof](../manuscripts/revised/rank7-v4.pdf) uses Frobenius divisibility and the [same 33 multiplication tables](../manuscripts/revised/catalogues/rank7.json). Extract the [reproduction ZIP](../manuscripts/revised/verification/rank7-v4-reproduction.zip). From the `rank7-v4` directory, check the digests and run the 33 manuscript tasks with Python 3.10 or later and assertions enabled.

~~~sh
sha256sum -c --quiet SHA256SUMS
python3 -BES verify.py --jobs 3 --verbose
~~~

The [verification guide](../manuscripts/revised/verification/rank7-v4/README.md) gives a second suite of 30 checks, including a C++17 interval calculation and a comparison with GAP character products. The two suites share inputs. The [change log](../manuscripts/revised/verification/rank7-v4/CHANGES.md) explains the mathematical dependencies. For numbered citations in rank eight use the [193-page v3](../manuscripts/revised/rank7.pdf) and its [original verification package](../manuscripts/revised/verification/rank7/README.md).

## Rank eight

The [reproduction package](../manuscripts/revised/verification/rank8-reproduction.zip) includes the source tables, tensors, modular data, code and certificates for the [rank-eight revision](../manuscripts/revised/rank8.pdf). Extract it and run the following from the directory containing the [guide](../manuscripts/revised/verification/rank8/README.md).

    python3 -B checks/run.py

To release memory between groups, run `python3 -B checks/replay.py --batch all` instead. The [batch driver](../manuscripts/revised/verification/rank8/checks/replay.py) runs all 582 calculations in 26 groups. The [proof index](../manuscripts/revised/verification/rank8/PROOFS.md) separates identification from construction. See the [audit scope](RANK8_CHANGES.md#verification) for the checks that were rerun. Complete human verification is pending.

The full replay runs offline. It requires Python 3.10 or later with assertions enabled, PARI/GP with `gp` on `PATH`, GMP with its C++ interface (`gmpxx`), and a C++17 compiler with signed 128-bit integers (`__int128`). Use `c++` or set `CXX`. Nos. 127 and 131 also require at least 64 bits of significand in `long double` or support for `__float128`. The [driver](../manuscripts/revised/verification/rank8/checks/run.py) checks the calculations and compares its output with the [expected transcript](../manuscripts/revised/verification/rank8/checks/expected.txt).

For a shorter check of the 134 realized rings, run `python3 -B checks/inventory.py`. The four former candidates have individual programs for [No. 94](../manuscripts/revised/verification/rank8/checks/a1.py), [No. 127](../manuscripts/revised/verification/rank8/checks/a2.py), [No. 131](../manuscripts/revised/verification/rank8/checks/a3.py) and [No. 134](../manuscripts/revised/verification/rank8/checks/a4.py). The manuscript explains the structural arguments and how each finite calculation enters its proof.

For [No. 103](../manuscripts/revised/rank8.pdf#page=292) run `python3 -B checks/replay.py he40`. This uses the [driver](../manuscripts/revised/verification/rank8/checks/he40.py), [coefficient data](../manuscripts/revised/verification/rank8/checks/he40.json) and [C++ implementation](../manuscripts/revised/verification/rank8/checks/he40.cc).

Use the [index of individual checks](../manuscripts/revised/verification/rank8/checks/index.md) to find the corresponding lines of the transcript. For example, `python3 -B checks/replay.py inventory pueight` runs just those two checks and compares their outputs. The [paper](../manuscripts/revised/rank8.pdf#page=2156) describes the mathematical inputs and their role in the proof.

### Independent comparison with the Atlas

The rank-eight proof uses no census. For the optional comparison with the earlier Atlas, run this command in the repository root.

    python3 -B manuscripts/revised/catalogues/compare_rank8.py

It compares all 512 coefficients per profile after a basis permutation. The [published maps](../manuscripts/revised/catalogues/rank8-atlas.json) identify all 96 profiles with realized rings. R8_3_928 is the quaternion ring, No. 94, and R8_3_1154 is the Hecke dual H₄, No. 96.

To check the Atlas after restoring the release data, run the following commands.

    python3 -B site/rank8_models.py --check
    python3 -B site/build_full_census.py --check
    python3 -B site/check_full_census.py --full --property-samples
    node site/tests/check_full_census.mjs

The first check tests the rank-eight profile maps and the [open census download](../site/dist/downloads/census-open-cases.py), which now contains only R9_2_137. The complete census check validates the indexed status of every class. These comparisons use the unchanged census inputs.

## Earlier atlas editions and evidence

### Checking the original evidence files

GitHub displays a typeset edition of 130 Markdown files in the evidence and supplements directories. The historical checks use the [original files](../data/manuscript_editions/github-math/originals.zip). The [checksum list](../data/manuscript_editions/github-math/receipt.json) records both editions. Run `python3 tools/markdown_edition.py --check` from the repository root to verify them without changing any files.

For the historical checks below, prepare a separate copy in a new directory. This takes about as much space as the checkout. The command verifies both editions before restoring the original Markdown in that copy. Run the remaining commands from the copy.

```sh
python3 tools/markdown_edition.py --stage ../classification-check
cd ../classification-check
```

> **AI-generated research; independent human verification pending.** Exact checks establish only their stated computational scope.

## Rank-seven correction (13 December 2026)

With Python 3.12 and a C++17 compiler, run the following from the
classification repository root.

```sh
python3 -m pip install -r supplements/rank7/requirements-m5.txt
python3 tools/restore_data.py
python3 supplements/rank7/software/verify_m5.py --jobs 4
python3 -O supplements/rank7/software/verify_m5.py --jobs 4
```

The verifier checks both proof-to-census basis maps against all 343
coefficients, preserves every source tensor and verifies that exactly
two of 10,006 decisions changed. It reconstructs the historical hashes
and replays all 5,804 exclusions and the single model at multiplicity
five. The two corrected exclusions rest on the
[proof in §13.5](../manuscripts/rank7/papers/inversion_orbifold_model.tex).
The October inversion calculations remain conditional on the withdrawn
actions. See the [supplement guide](../supplements/rank7/README.md) for
the release archive, dependencies and individual replay options.

The historical publication checks and atlas tests require a full
checkout. Install the atlas dependencies described below and use Node.js
with npm for the site checks. The historical run extracts nested copies
of the earlier releases. Set `TMPDIR` to a volume with sufficient free space
and run the two modes sequentially. For a shallow checkout, first fetch
the pinned pre-audit commit with
`git fetch --no-tags --depth=1 origin 111137a3e3ddf93be340b39c8a7c7b6ea94b844c`.

```sh
python3 tools/verify_current_publication.py --historical
python3 -O tools/verify_current_publication.py --historical
# Build the untracked census index with a C++17 compiler and Boost headers.
python3 site/build_full_census.py --check
npm --prefix site run check
npm --prefix site run census:check
```

The rank-seven realized list should contain 13, 10, 2, 2 and 1 rings
at exact multiplicities one through five. Both corrected IDs remain
searchable in the full census with general exclusions.

## Merged rank-six classification (4 December 2026)

The current [book](../manuscripts/rank6.pdf) proves sphericality and an
unrestricted 61-ring classification. It retains the full mathematical text and
coefficient tables in [one TeX source](../manuscripts/rank6.tex). From the
repository root, using Python 3.10 or later with assertions enabled:

```sh
python3 -m pip install numpy sympy
cd supplements/rank6/merged
python3 code/verify_release.py --output certification/new-core-replay
python3 code/verify_census_overlay.py --output certification/new-census-check.json
python3 code/verify_printed_c5_certificate.py --tex ../../../manuscripts/rank6.tex --output certification/new-printed-check.json
```

The complete sphericality replay also requires a C++17 compiler with 128-bit
integer support:

```sh
python3 code/verify_release.py --suite all --jobs 2 --output certification/new-all-release-suites
```

Read the [package guide](../supplements/rank6/merged/README.md),
[code inventory](../supplements/rank6/merged/code/README.md) and
[certification scope](../supplements/rank6/merged/certification/README.md)
before selecting a suite. `all` means all named release suites; it does not
regenerate the raw multiplicity-nine census or rerun every historical
exclusion. The exact C5+40 replay regenerates the tensor, checks the linear
and Gram identities independently, and verifies the complete cubic system
with deterministic characteristic-zero lifting. The [four-prime checker](../supplements/rank6/merged/certification/round_e/verify_exact_izumi_dense.py) independently evaluates every external cubic entry without using the charge-support reduction. Its [archived output](../supplements/rank6/merged/certification/round_e/dense_reconstruction.json) records all 256 evaluations. The model and overlay checks
compare full tensors; categorical construction and completeness arguments
remain mathematical obligations in the manuscript.

The unchanged bounded census has 25,362 exclusions, 59 models and no unresolved
case. Two further models at multiplicities 16 and 40 give the unrestricted
total of 61. The sharp dimension and coefficient bounds follow from that
classification and are not an independent justification of the census cutoff.

## Rank-five sharp classification (24 November 2026)

The current rank-five paper proves sphericality and Galois pseudo-unitarity
and classifies all seventeen based rings, without an initial pivotality
assumption. From the repository root:

```sh
python3 -m pip install sympy==1.14.0 numpy==2.3.5
cd supplements/rank5/sharp
python3 verify.py
```

Use Python 3.12 and a C++17 `g++` compiler with OpenMP support. Run ordinary
Python with assertions enabled, without `-O`. The replay checks eighteen
structural calculations, regenerates 269 rings of multiplicity at most four,
retains 114 within the sharp dimension bound, and verifies 97 exclusions
and seventeen model identifications. The categorical reductions and finite
search bounds are proved in the paper; matching model tensors does not
replace the cited categorical constructions. See the
[reading guide](../manuscripts/rank5/README.md),
[paper](../manuscripts/rank5.pdf) and
[exact replay and optional checks](../supplements/rank5/sharp/README.md).

## Rank-four publication revision (8 December 2026)

The current paper and supplement are maintained in the [dedicated rank-four repository](https://github.com/sebastienpalcoux/fusion-categories-rank-four). Its [verification guide](https://github.com/sebastienpalcoux/fusion-categories-rank-four/blob/6dd8503a438b5c8cfcc564afdfb8a9dc048400b7/supplementary/README.md) covers the sphericality arithmetic, complete 8,977-ring census, 8,962 exclusions and fifteen model identifications. From that repository's root:

```sh
python3 supplementary/check.py
```

The [series PDF](../manuscripts/rank4.pdf) and [TeX](../manuscripts/rank4.tex) have the same mathematical content and authors under the generic series title. [Pinned source and file identities](../manuscripts/hexagon/rank4-source-identities.json) document this relation.

Ranks two and three retain their computer-free proofs. The [19 November rank-four sphericality verifier](../supplements/rank4/sphericality/README.md) and its 1,692-ring input census support [Hexagon v1](https://hexagonmath.org/2611.00645v1); they remain historical and are not the current rank-four replay.

## Earlier atlas and frontier verification

The following workflow retains its separate atlas and frontier scope. After cloning the classification repository:

~~~sh
python3 -m pip install sympy==1.14.0 numpy==2.3.5 pypdf==6.10.0
python3 tools/restore_data.py
python3 tools/verify_current_publication.py
python3 tools/verify_current_publication.py --metadata-only
python3 evidence/frontier/replay/current/run_checks.py --include-native --receipt /tmp/fusion-frontier-current.json
python3 evidence/frontier/replay/run_checks.py
~~~

The first command installs the verification dependencies; the second restores
checksummed data. The next two validate the accepted current status overlays,
documents, website copies, profile scopes and tensors; full mode also
recomputes structural ring properties. The frontier runner retains its earlier
28-check scope, including the R137 certificates and exact B20-02148 comparison.
The final command separately replays twelve frozen predecessor checks,
including the six complete-domain R1768 separators. Those frontier runners do
not verify the new rank-six constructions or perform an associator search.
Run them with ordinary Python, since some short matrix verifiers use assertions.

For runtime dependencies and the explicit inherited mathematical premises, read [the current proof index](../evidence/frontier/README.md) and [R1768 replay instructions](../evidence/frontier/replay/new/r1768/REPLAY_README.md).

Earlier categorical certificates stay in their frozen rank-specific contexts. The current replay does not claim to repeat every previous exclusion or establish external hypotheses by arithmetic alone. [Manuscripts](../manuscripts/README.md) identify the corresponding proof for each rank.
