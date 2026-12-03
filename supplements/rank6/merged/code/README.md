# Rank-six classification: code and release verification

This code accompanies the single merged manuscript *Grothendieck rings of complex fusion categories: rank 6*. The completed registry contains **61 realized based rings**, including the exact unitary near-group construction C5+40. All mathematical statements, reductions and construction proofs are in the manuscript; these files reproduce its finite calculations and certificates.

## Portable release suites

Use Python 3.10 or later with assertions enabled, NumPy and SymPy. The sphericality suite additionally needs `c++`, a C++17 compiler supporting 128-bit integers, such as GCC or Clang. The selected release suites work offline after these dependencies are installed.

From the directory containing `code/`:

```sh
python -m pip install numpy sympy
python code/verify_release.py --list
python code/verify_release.py --output certification/core-replay
python code/verify_release.py --suite all --jobs 2 --output certification/all-release-suites
```

The output directory must be empty and outside `code/`. If omitted, a new timestamped directory is created under `certification/` beside `code/`. Each replay copies the full input tree to a temporary directory, runs there, and writes individual logs, an input hash manifest and `SUMMARY.json` to the chosen output directory. The C5+40 subdriver also saves its exact reconstruction, linear/Gram and complete CRT summaries there. Frozen inputs remain unchanged. The driver refuses optimized Python (`-O` or `-OO`).

| Suite | Exact scope |
|---|---|
| `core` (default) | Six registry/statistical checks plus the complete exact C5+40 construction and recount. |
| `registry` | All 61 multiplication tensors, isomorphism distinctions, displayed dimensions, degree/multiplicity/duality counts, rank-three subcategories, integral/rational-power simples and the related historical census checks. |
| `c5` | Regenerate all orbit positions; reconstruct the complete tensor; verify all linear and Gram identities; verify every Izumi equation with the deterministic CRT lifting bound; recount the affected classification data. |
| `sphericality` | The full original driver with 57 top-level checks, including nested field enumerations and exact interval certificates. |
| `new-models` | Klein coefficient-category pentagons/hexagons and exact associators, with fresh fusion-tree compilation; direct characteristic-zero half-E6 identities; both Ising and rank-eight bridge interval certificates; complete C5+40 construction. |
| `classification` | The eighteen explicitly listed cubic, quartic, subcategory and tensor-generator audit programs. |
| `all` | The union of these release suites, with duplicate tasks run once. |

Use `--suite NAME --list` to see every command, and repeat `--suite` to combine selected suites. `--jobs` controls concurrent top-level tasks; `--spherical-jobs` controls workers within the 57-check sphericality driver. A zero exit status means every selected task passed.

Two additional checks use the complete release rather than the isolated code tree:

```sh
python code/verify_census_overlay.py --output certification/new-census-check.json
python code/verify_printed_c5_certificate.py --tex /path/to/rank6.tex --output certification/new-printed-c5-check.json
```

The first checks the seven inherited payload identities, all 25,421 census IDs, the current status overlay and all 59 census-to-model tensor isomorphisms. The second independently compares all 136 printed orbit representatives with the exact constructor and checks the displayed support counts, rational coefficient norm, denominator, height bound and CRT prime product. They do not repeat the complete cubic-equation replay, which belongs to the `c5` suite.

**Scope of `all`:** this means all suites listed above. It is not a fresh enumeration of the raw 25,421-ring census and does not claim to execute every individual historical search program. The manuscript links the additional programs at their uses. A successful arithmetic replay verifies its implemented finite gates; the manuscript supplies the reductions proving that those gates cover the mathematical cases.

## Data and layout

- `rank6_models.json` is the current 61-ring model registry. Its tensor convention is `N[i][j][k] = [X_i X_j : X_k]`.
- `rank6_atlas_crosswalk.json` retains the original multiplicity-nine scope: 57 original models and two formerly unresolved atlas tensors, both now realized. Its historical `modeled` and `unresolved` partition keys are retained for reproducibility. They do not describe the current theorem's status.
- `model_sources/` contains the original public model registries at the revisions recorded in the crosswalk. Their 57-model scope is historical.
- `classification/` contains the classification and three earlier new-model constructions. `verify_release.py --suite classification --list` names the selected audit subset.
- `sphericality/` contains the published sphericality checks and its own complete `verify.py` driver.
- `c5_40/exact_construction/` contains the exact C5+40 tensor, its 136 printed orbit representatives, reconstruction and complete equation verifiers. `c5_40/run_all_checks.py` orchestrates these checks.
- `c5_40/classification_data/` preserves the construction round's independent 61-ring recount inputs.
- `experimental/` retains earlier numerical searches and checkpoints for provenance. They are outside the proof certificates and release suites.

Some individual historical programs outside the release suites use additional dependencies, including SciPy or GMP development libraries. Consult those programs and their local instructions when replaying them. The merged manuscript's code links specify the applicable verifier for each argument.
