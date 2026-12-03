# Verify the current publication

> **AI-generated research; independent human verification pending.** Exact checks establish only their stated computational scope.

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

## Revised ranks 2–4 series (19 November 2026)

Ranks two and three have computer-free proofs. The rank-four paper has a compact local sphericality replay, followed mathematically by the cited pivotal classification. After cloning the repository:

```sh
cd supplements/rank4/sphericality
python3 verify.py --manuscript ../../../manuscripts/rank4.tex
```

Use Python 3.10 or later, SymPy and a C++17 compiler. This freshly regenerates the 1,692-ring ordinary census, checks the local descent to zero nonspherical candidates, verifies the analytic estimates, and checks all fifteen model tensors and the printed model table. See the [complete scope](../supplements/rank4/sphericality/README.md) and [paper](../manuscripts/rank4.pdf).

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

