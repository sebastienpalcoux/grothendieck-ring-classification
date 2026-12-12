# Rank-seven Grothendieck rings through multiplicity five

**Correction of 13 December 2026.** Of the 10,006 supplied fusion rings,
9,978 admit no complex categorification and 28 have unitary models.
At exact multiplicity four the two models are the quaternion
equivariantization `R7_4_2` and the twisted quaternion model `R7_4_2019`.
The sole model at multiplicity five is `R7_5_5678`, the representation
ring of AGL(1,7).

[Corrected archive](https://sebastienpalcoux.github.io/grothendieck-ring-classification/downloads/rank7-corrected-through-m5.zip) ·
[Manuscript](../../manuscripts/rank7/papers/manuscript.pdf) ·
[Proof of the two exclusions](../../manuscripts/rank7/papers/inversion_orbifold_model.tex) ·
[Verification manifest](MANIFEST.json)

> **AI-generated research · independent verification pending.** The
> categorical proofs await independent human review and formalization.
> Computational checks establish only the finite claims described below.

| Exact multiplicity | Rings | General exclusions | Unitary models | Open |
|---:|---:|---:|---:|---:|
| 1 | 43 | 30 | 13 | 0 |
| 2 | 319 | 309 | 10 | 0 |
| 3 | 1,059 | 1,057 | 2 | 0 |
| 4 | 2,780 | 2,778 | 2 | 0 |
| 5 | 5,805 | 5,804 | 1 | 0 |
| **Total** | **10,006** | **9,978** | **28** | **0** |

## Why the two decisions changed

Section 13.5 withdraws Theorems 38 and 39 of the earlier manuscript.
The left and right character shifts agree after descent, so the proposed
actions fix the quotient generator. The old inversion programs verify
conditional tensor identities. The revised theorem (`thm:twist-order`)
uses the orders of twists in the Drinfeld center to exclude both rings
over the complex numbers, without assuming pivotality.

The [correction code](software/twist_order_correction.py) checks all
343 coefficients of each ring. The line numbers are one-based in
`data/rank7_tables.txt.gz`. The tuples give zero-based census indices
in the proof order (1, g, h, gh, X, U, V).

| Ring | Line | Proof basis in census indices |
|---|---:|---|
| `R7_4_35` | 82 | (0, 1, 5, 2, 6, 3, 4) |
| `R7_4_2665` | 3,980 | (0, 1, 6, 2, 5, 3, 4) |

The current ledger is `output/rank7_ledger.json`. All 10,006 tensors,
their identifiers and the other 10,004 decisions are unchanged. The
[October records](data/history_20261020/) retain the withdrawn entries
with their catalogue positions and the original replay receipts.
The two releases named `rank7-certified-through-m4.zip` and
`rank7-certified-through-m5.zip` describe the historical classification.
Their model counts include both withdrawn claims. The older diagnostic
`output/m5/replay_without_scipy.json` covers a preliminary ledger with
15 open cases. Only `replay_normal.json` and `replay_optimized.json` in
that folder certify the current multiplicity-five computational replay.
Use `--output PATH` to save a fresh timing report separately.

## Reproduce the current checks

Use Python 3.12 and a C++17 compiler. From the full repository root,
restore the pinned inputs with `python3 tools/restore_data.py`. The
corrected archive already includes the inputs for the following commands,
which run at the root of either the checkout or the extracted archive.

```bash
python3 -m pip install -r supplements/rank7/requirements-m5.txt
python3 supplements/rank7/software/verify_m5.py --jobs 4
python3 -O supplements/rank7/software/verify_m5.py --jobs 4
```

The verifier compares the current prefix with the 4,201 historical
records after applying the two specified changes. It reconstructs the
original ledger and model catalogue and checks their hashes. It also
replays the 5,804 exclusions at multiplicity five and compares the
remaining tensor with the character table construction. The
`--metadata-only` option skips the certificate replay. Completeness
of the enumeration at multiplicity five relies on the producer's report.

NetworkX supports the Morita-dual enumeration and python-flint the
integer-order checks. SciPy is optional for discovery. The assertion-based
checks for `R7_5_4982` run in an unoptimized child even under `-O`.
For slower machines, `python3 tools/replay_m5_ci.py --jobs 2` extends
the native enumeration timeout. Use `python3 -O` for the optimized run.

## Replay the historical checks

In the full repository, run the following after restoring the inputs.

```bash
python3 tools/verify_current_publication.py --historical
python3 -O tools/verify_current_publication.py --historical
```

Historical checks use compatible snapshots. Run the older `analyze.py`
and `verify.py` only with their original multiplicity-four inputs.
See the [historical full replay guide](../../evidence/prepublication_20261017/FULL_REPLAY.md)
and the [current verification guide](../../docs/VERIFY.md).
