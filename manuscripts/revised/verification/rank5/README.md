# Verification for rank 5

[Classification](../../rank5.pdf) · [Fusion tensors](../../catalogues/rank5.json)

[Programs and data](Rank5_Classification/) · [Recorded results](Rank5_Classification/verification.txt) · [Original reproduction archive](https://github.com/sebastienpalcoux/grothendieck-ring-classification/blob/0521dc3ecbf08093bb7e2ecd0138ae534b72d0ba/manuscripts/revised/verification/rank5-reproduction.zip)

The programs and machine-readable inputs are unchanged. The archive also preserves the earlier paper and its original numbering. To run the checks, use Python 3.9 or later in `Rank5_Classification`, with assertions enabled.

    python3 -B verify.py

The [verification](Rank5_Classification/verify.py) checks the [products](Rank5_Classification/products.pdf) and the [recognition table](Rank5_Classification/end.tex) extracted from the paper.
