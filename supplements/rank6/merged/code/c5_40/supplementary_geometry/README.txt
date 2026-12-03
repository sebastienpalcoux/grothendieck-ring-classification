Additional exact structural results from Round 12
================================================

The full updated manuscript includes the frame classification, restrictions
on tensor symmetries, mixed-frame compatibility, cap saturation, cubic and
quartic identities, and the explicit simultaneous local cap completion.
These results are preserved here with their exact verification programs.
They are not prerequisites for the affirmative existence certificate in
../exact_construction. References to a result not constructing an associator
describe that result's own scope; existence is settled by the exact tensor.

Run the earlier geometry checks with:
    python verify_all.py
The included log records the completed 12-stage run (the first stage itself
contains 13 frame subchecks). Use Python with NumPy and SymPy.

For the later local cap construction, run from local_cap_completion:
    python verify_exact_cap_completion.py
    python exact_cap_spin32_cp.py
    python verify_cap_completion_stabilizer.py

The local A6 geometry is not claimed to give tensor autoequivalences.
The stabilizer calculation concerns the displayed local projection family.
