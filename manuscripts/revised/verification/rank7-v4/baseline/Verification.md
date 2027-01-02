# Rank seven verification guide

[Classification](../../../rank7.pdf) · [Ring tables](tables.pdf) · [Exact data](realized_rings.json) · [Recorded results](verification.txt)

Run [the replay driver](replay.py) here with Python 3.10 or later, leaving assertions enabled. Select any one or more groups with the repeatable option `--only`.

    python3 -B replay.py --jobs 3
    python3 -B replay.py --only inventory --only hecke

| Group | Programs in replay order |
| --- | --- |
| inventory | [catalogue.py](catalogue.py), [tables.py](tables.py), [realized_inventory.py](arithmetic_certificate/realized_inventory.py) |
| integral | [odd_check.py](arithmetic_certificate/odd_check.py), [small_integral.py](arithmetic_certificate/small_integral.py), [group_models.py](arithmetic_certificate/group_models.py) |
| upper | [upper_checks.py](arithmetic_certificate/upper_checks.py), [upper_sextic.py](arithmetic_certificate/upper_sextic.py), [conductor11_ring.py](quintic_certificate/conductor11_ring.py) |
| cubic | [cubic_r23_descent.py](cubic_certificate/cubic_r23_descent.py), [cubic_r23_units.py](cubic_certificate/cubic_r23_units.py) |
| quartic | [quartic_r23_descent.py](arithmetic_certificate/quartic_r23_descent.py), [quartic_high.py](arithmetic_certificate/quartic_high.py), [quartic_high_dyad.py](arithmetic_certificate/quartic_high_dyad.py) |
| noncommutative | [noncommutative.py](arithmetic_certificate/noncommutative.py) |
| descent | [uniform_quadratic.py](arithmetic_certificate/uniform_quadratic.py), [quadratic_two_descent.py](arithmetic_certificate/quadratic_two_descent.py) |
| quadratic | [q_one.py](arithmetic_certificate/q_one.py), [q_two.py](arithmetic_certificate/q_two.py), [five_four_five_positive.py](arithmetic_certificate/five_four_five_positive.py), [q_four_residues.py](arithmetic_certificate/q_four_residues.py), [near_six.py](arithmetic_certificate/near_six.py), [q_repeat.py](arithmetic_certificate/q_repeat.py), [q_multi.py](arithmetic_certificate/q_multi.py), [q_five_frames.py](arithmetic_certificate/q_five_frames.py) |
| hecke | [verify.py](hecke_module_certificate/verify.py), [bridge.py](hecke_module_certificate/bridge.py), [gram.py](hecke_module_certificate/gram.py) |
| star | [star_morita.py](star_certificate/star_morita.py), [star_rings.py](star_certificate/star_rings.py) |

The checked TeX inputs are the [model list](realized_inventory.tex), [recognition table](recognition.tex), [quadratic descent rows](uniform_quadratic.tex), [braid intertwiners](hecke_dual.tex) and [multiplication tables](tables.tex). They preserve the reference fields in the original dataset. For row 14 the classification also cites its proposition on the two matrix actions. The tensors agree.

The [original reproduction archive](https://github.com/sebastienpalcoux/grothendieck-ring-classification/blob/0521dc3ecbf08093bb7e2ecd0138ae534b72d0ba/manuscripts/revised/verification/rank7-reproduction.zip) includes the longer guide to the computations, the complete TeX context for the inputs and the companion papers. Follow its section and page references in that edition.
