"""All-height integral-simple consequences once the small-subcategory reductions apply."""
import json
from itertools import combinations
from math import ceil
from pathlib import Path

from sympy import Matrix, Rational, sqrt, symbols

path = Path(__file__).resolve()
atlas = next(p for p in (path.parent.parent/"rank6_atlas_crosswalk.json",
                          path.parent.parent/"round6_release/rank6_atlas_crosswalk.json") if p.is_file())
data = json.loads(atlas.read_text())
x = symbols("x")


def perron(matrix):
    """Isolate the largest real root and decide whether it is an integer."""
    polynomial = matrix.charpoly(x).as_poly().sqf_part()
    (lower,upper), _ = polynomial.intervals(eps=Rational(1,10**6))[-1]
    integer = int(ceil(lower))
    if integer > upper or polynomial.eval(integer) != 0:
        integer = None
    return integer, lower, upper, polynomial


def four_subcategories(r, dim):
    names = set()
    n, dual = r["N"], r["dual"]
    for subset in combinations(range(1,6),3):
        four = {0,*subset}
        rest = set(range(6))-four
        if any(dual[i] in rest or any(n[i][j][k] for j in four for k in rest) for i in four):
            continue
        numbers = [dim[i] for i in four]
        if numbers.count(1)==4:
            names.add("pointed")
        elif numbers.count(2)==2 and numbers.count(1)==2:
            g, = (i for i in subset if dim[i]==1)
            a,b = (i for i in subset if dim[i]==2)
            assert n[g][a][a] == n[g][b][b] == 1
            assert n[a][a][0] == n[b][b][0] == n[a][a][b] == n[b][b][a] == 1
            names.add("D10")
        else:
            assert numbers.count(None)==2 and numbers.count(1)==2
            g, = (i for i in subset if dim[i]==1)
            fib = next(i for i in subset if n[i][i][i]==n[i][i][0]==1 and sum(n[i][i])==2)
            other, = four-{0,g,fib}
            assert n[g][fib][other]==n[fib][g][other]==1
            names.add("Fib x C2")
    return names


records = {}
for status in ("modeled","unresolved"):
    for r in data[status]:
        matrices = [Matrix(n) for n in r["N"]]
        dims = [perron(n)[0] for n in matrices]
        squares = [perron(n*n)[0] for n in matrices]
        casimir = sum((n*matrices[r["dual"][i]] for i,n in enumerate(matrices)), Matrix.zeros(6))
        rows = four_subcategories(r,dims) if any(d and d>1 for d in dims) else set()
        records[r["id"]] = dict(status=status, dims=dims, squares=squares,
                                D=perron(casimir), four=rows, mu=r["maximum_multiplicity"])
known = {i:r for i,r in records.items() if r["status"]=="modeled"}
integer = {i:r for i,r in known.items() if any(d and d>1 for d in r["dims"])}
radical = {i:r for i,r in known.items() if any(d and d>1 for d in r["squares"])}
four = {i:r for i,r in integer.items() if r["four"]}
for group,count in ((integer,16),(radical,26),(four,12)):
    assert len(group)==count
assert {i for i,r in integer.items() if None in r["dims"]} == {
    "R6_1_37","R6_1_10","R6_1_26","R6_3_218","R6_2_69"}
assert {i for i,r in integer.items() if r["D"][0] is None} == {"R6_1_37","R6_3_218"}
assert {d for r in radical.values() for d in r["squares"] if d} == {1,2,4,5,8,9,16,25,36,49,64}
assert {i for i,r in four.items() if "D10" in r["four"]} == {"R6_1_10","R6_1_26","R6_2_105","R6_3_218"}
assert {i for i,r in four.items() if "Fib x C2" in r["four"]} == {"R6_1_37"}
assert sum("pointed" in r["four"] for r in four.values())==7
for group in (integer,radical,four):
    assert max(r["mu"] for r in group.values()) == group["R6_7_572"]["mu"] == 7
    winner = "R6_3_218" if group is four else "R6_3_47"
    i,a,b,p = group[winner]["D"]
    assert all(k==winner or r["D"][2]<a for k,r in group.items())
    if group is four:
        d = 45+15*sqrt(5)
        assert p.eval(d).expand()==0 and a<d<b
    else:
        assert i==168
ising_extension = records["R6_8_1660"]
assert {d for d in ising_extension["squares"] if d}=={1,2}
assert ising_extension["mu"]==8
d_is = 144+96*sqrt(2)+80*sqrt(3)+56*sqrt(6)
_, a, b, p = ising_extension["D"]
assert p.eval(d_is).expand()==0 and a<d_is<b and d_is>168
# The frozen census registry retains its original status partitions.
# The Ising extension is realized by the construction in the manuscript.
complete_radical = dict(radical, R6_8_1660=ising_extension)
assert len(complete_radical)==27
assert max(r["mu"] for r in complete_radical.values())==8
assert all(k=="R6_8_1660" or r["D"][2]<a
           for k,r in complete_radical.items())
assert {d for d in records["R6_4_155"]["squares"] if d}=={1}
# The two residual tables beyond the atlas's coefficient range.
# In the C5 case d² has nonzero sqrt(5) coefficient.
d_near=20+9*sqrt(5)
assert (d_near**2).expand().coeff(sqrt(5))!=0
# In the half-E6 case the discriminant of t²-(4+2sqrt(3))t-1 is
# 32+16sqrt(3). Its square root is 2sqrt(6)+2sqrt(2), outside Q(sqrt(3)).
t=2+sqrt(3)+sqrt(6)+sqrt(2)
assert (t**2-(4+2*sqrt(3))*t-1).expand()==0
for d in (1+sqrt(3),t,(1+sqrt(3))*t):
    assert not (d**2).expand().is_rational
print("16 integral-simple rings; 27 realized rational-power rings; 12 with a rank-four subcategory.")
print("Radical squares:",sorted({d for r in radical.values() for d in r["squares"] if d}))
