# Reproducing the independent census and model checks

From the root of the extracted book, use Python 3.10 or later with NumPy, SymPy and SciPy. Use the classification checkout accompanying this edition for the two original lower-rank model files and the negative controls on its certificate workers. Set `RANK6_REPO` to the checkout's absolute path. The recorded runs used Python 3.12.16, NumPy 2.3.5, SymPy 1.14.0 and SciPy 1.17.0.

```sh
P=certification/round_f/independent
python -B "$P/dnumber.py"
python -B "$P/subrings.py" --repository "$RANK6_REPO"
python -B "$P/model_counts.py"
```

Each command exits with a nonzero status on failure. The corresponding `.log` files in this directory contain the successful output. The programs resolve book inputs relative to their own location. The subring command recomputes the d-number exclusions so that it can compare the entire union by ID in one run.

- `dnumber.py` forms the regular Casimir directly from the multiplication table and recovers its characteristic polynomial from traces of powers. For each historical d-number witness it checks irreducibility, exact divisibility and the obstruction. For the remaining tensors it factors the full characteristic polynomial. For a conjugate of degree d and norm N, it tests whether its dth power divided by N is an algebraic integer by calculating a companion-matrix characteristic polynomial. The normalized power has norm of absolute value one. This implements the Galois-invariant principal-ideal criterion and yields the sorted-ID digest for the 23,811 exclusions.
- `subrings.py` constructs all unit-preserving labellings of the unrestricted lower-rank models, verifies the SHA-256 digests of the rank-four and rank-five repository sources, and directly tests all eligible subsets of every rank-six tensor for closure. It compares the resulting union with the recorded residual IDs, performs conjugate-ratio and basis-relabelling checks on a fixed sample of 150 and every noncommutative ring, and checks deliberately corrupted inputs and certificates. The eight worker controls consist of one valid certificate and seven rejected mutations. The programs print SHA-256 digests of ID sets using lexicographic sorting, UTF-8 encoding and one newline after each ID.
- `model_counts.py` derives duality from the coefficient of the unit, forms the regular Casimir by basis multiplication, and identifies its largest root with exact rational Sturm tests. It divides the matrix-block eigenvalue by two to obtain the formal codegree for a noncommutative rank-six ring. It compares the complete recomputed census of the 61 models, including degree, duality, fields and the three sharp windows, with `../models.json`.

The library reference for d-numbers and the Casimir is V. Ostrik, *On formal codegrees of fusion categories*, Theorem 1.2 and Lemmas 2.6–2.7. The lower-rank classifications and their scope are listed in the rank-series table in the book. [Ostrik's paper](https://arxiv.org/abs/0810.3242) · [classification repository](https://github.com/sebastienpalcoux/grothendieck-ring-classification)
