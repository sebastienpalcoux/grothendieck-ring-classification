"""Exact fusion-dimension obstruction for the rank-eight Morita companion."""
from pathlib import Path
import json
from sympy import QQ, Rational

data_path = next(p for p in (Path(__file__).with_name("ising_center_40.json"),
                            Path(__file__).resolve().parent.parent / "classification/ising_center_40.json") if p.exists())
catalog = json.loads(data_path.read_text())
field = QQ.cyclotomic_field(48)
z = field.unit
row = [
    sum((field(c) * z**n for n, c in enumerate(catalog["polynomials"][entry])), field.zero)
    / field(catalog["denominator"]) for entry in catalog["S"][0]
]
dimension, d16, d17 = field.one / row[0], row[16] / row[0], row[17] / row[0]
assert d16 == d17
sqrt2, sqrt3 = z**6+z**-6, z**4+z**-4
assert row[16] == row[17] == field.one/field(4)
assert d16 == field(36)+24*sqrt2+20*sqrt3+14*sqrt2*sqrt3
assert dimension == 4*d16
for multiplicity, expected in ((1, Rational(7344, 2593)), (2, Rational(35280, 21601))):
    target = dimension / (field.one + field(multiplicity) * d16)
    constant = target.to_list()[-1]
    assert constant == expected and constant.denominator != 1
    print(f"m = {multiplicity}, constant coefficient = {constant}")
