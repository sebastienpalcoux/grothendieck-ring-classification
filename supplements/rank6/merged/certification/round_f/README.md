# Reproducing the edition-f checks

Run commands from the root of the extracted book with Python 3.10 or later and assertions enabled. The Python verifiers use NumPy and SymPy. Some of the original case workers and their negative controls also use SciPy. The constructions also use mpmath, normally installed with SymPy. The native programs need a C++17 compiler with 128-bit integers. The sextic replay additionally enables the compiler’s undefined-behavior sanitizer.

## Bounded census

```sh
python -B certification/round_f/verify_census.py > /tmp/rank6-f-census.json
cmp /tmp/rank6-f-census.json certification/round_f/census_fresh.json
python -B certification/round_f/verify_coverage.py
```

The [independent implementations](independent/README.md) reproduce the union of 24,140 exclusions by a second exact calculation, and check the model counts separately.

The first command compares the two raw archives, checks associativity and the based-ring axioms, and applies the formal-codegree and lower-rank subring obstructions. The second verifier checks the remaining ledger records against 1,211 individual worker results and the eleven frozen multiplicity-nine proofs. Its expected summary is in `coverage.json`.

To run the 1,211 workers afresh, check out the classification repository at the commit accompanying this edition and run its `tools/restore_data.py` first. Then set `RANK6_REPO` to the absolute path of that checkout and run the following from the extracted book. The output filename must be new.

```sh
SYMPY_GROUND_TYPES=python OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
python -B certification/round_f/replay_remaining.py --repository "$RANK6_REPO" \
  --audit certification/round_f/census_fresh.json --jobs 4 \
  --output /tmp/rank6-f-workers.jsonl
```

The worker output order depends on scheduling, and elapsed times depend on the machine. Match records by case identifier, certificate digest, certificate kind and pass status. The other eleven proofs use `evidence/correctness_20261025/replay_immutable_m9.py` in the classification repository. Its source-commit check requires the corresponding Git history. The fresh `immutable-m9/` directory contains the receipt, individual case results and run log.

## Released models and constructions

```sh
python -B certification/round_f/verify_model_counts.py
python -B certification/round_f/verify_trace_frames.py
python -B certification/round_f/verify_cartan.py
python -B certification/round_f/sextic_full_replay.py . --workers 4
```

The native sextic traversal uses the released field multiplication tables and lattice data. It checks all four counts for every one of the 131 triples and identifies the two six-element norm-hit orbits. The Cartan trace check computes the exhibited near-group tensors over their radical coefficient field. The 29 core tasks, including the 57 sphericality checks, have individual logs in `release/`. The independent four-prime reconstruction result is in `dense.json`. The main book’s README gives their replay commands.

The final PDF contains 2,966 internal link annotations, 526 external link annotations and 236 outline entries. All internal destinations and outline pages were resolved, and every link rectangle lies within its page.

The [chapter review](MATHEMATICAL_REVIEW.md) explains which proofs each computation supports. The [document audit](../FINAL_DOCUMENT_AUDIT.json) and [identity record](../MANUSCRIPT_IDENTITY.json) describe the final TeX and PDF.
