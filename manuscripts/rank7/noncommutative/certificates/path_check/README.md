# Independent verification in the uncompressed path basis

This calculation verifies the same depth-five flatness identities as `flat_transport.py`, starting from the oriented cells and retaining every length-five path. The four components are exact integers in the basis 1, φ, i, iφ with common denominators. Python generates the elementary path layers. The C++ checker uses the GMP library for arbitrary-precision integers.

From this directory on a system with a C++17 compiler and GMP development files, run

```sh
python flat_graph.py ../connection57.json /tmp/rank7-flat-graph.in
c++ -O3 -std=c++17 flat_exact.cpp -lgmpxx -lgmp -o /tmp/rank7-flat-exact
/tmp/rank7-flat-exact < /tmp/rank7-flat-graph.in
```

At depth five in each shading the output reports 110000 vanishing off-block entries and 67401 consistency comparisons. The test works on the finite fixed graph and requires no phase search.
