# Verification for rank 4

[Classification](../../rank4.pdf) · [Fusion tensors](../../catalogues/rank4.json)

[Programs and data](Rank4_Classification/) · [Recorded results](Rank4_Classification/verification.txt) · [Original reproduction archive](https://github.com/sebastienpalcoux/grothendieck-ring-classification/blob/0521dc3ecbf08093bb7e2ecd0138ae534b72d0ba/manuscripts/revised/verification/rank4-reproduction.zip)

The programs and machine-readable inputs are unchanged. The archive also preserves the earlier paper and its original numbering. To run the checks, use Python 3.9 or later in `Rank4_Classification`, with assertions enabled.

    python3 -B verify.py
    python3 -B recognize.py

The [model check](Rank4_Classification/verify.py) reads the classification table with its caption from [`rank4.tex`](Rank4_Classification/rank4.tex). This file is a table extract. See the [products](Rank4_Classification/products.pdf) and [recognition note](Rank4_Classification/recognition.pdf). The optional independent [census replay](Rank4_Classification/census/census.cpp) needs C++17.

    g++ -std=c++17 -O2 census/census.cpp -o census-check
    ./census-check
