"""Compare Casimir Perron roots on the 57 original models and both later-realized atlas tensors."""
from pathlib import Path
import json
import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
x = sp.Symbol("x")
data = json.loads((ROOT / "rank6_atlas_crosswalk.json").read_text())
results = []
for group in ("modeled","unresolved"):
    for row in data[group]:
        mats = [sp.Matrix(v) for v in row["N"]]
        central = sum((v*v.T for v in mats), sp.zeros(6))
        factors = central.charpoly(x).as_poly().factor_list()[1]
        intervals = [(bounds, factor) for factor, _ in factors
                     for bounds, _ in factor.intervals(eps=sp.Rational(1,10**7))]
        (lo,hi),poly = max(intervals,key=lambda item:item[0][0])
        assert all(b<=lo for (a,b),f in intervals if f!=poly or a!=lo)
        results.append((group,row["id"],row["maximum_multiplicity"],lo,hi,poly))
for cap,n,u in [(215,54,1),(270,55,1),(303,55,1)]:
    assert all(hi<=cap or lo>cap for _,_,_,lo,hi,_ in results)
    kept=[row for row in results if row[4]<=cap]
    assert sum(row[0]=="modeled" for row in kept)==n
    assert [row[1] for row in kept if row[0]=="unresolved"]==["R6_4_155"]
    assert max(row[2] for row in kept)==7
    print(cap,n,u,max(kept,key=lambda row:row[3])[1])
ah=[row for row in results if 215<row[3] and row[4]<=303]
assert len(ah)==1 and ah[0][5].as_expr()==x**2-272*x+1088
assert "Asaeda" in str(next(row for row in data["modeled"] if row["id"]==ah[0][1])["atlas_models"])
