"""Enumerate rank-three subrings and certify the FP-dimension maxima in the modeled atlas."""
import json
from itertools import combinations
from pathlib import Path

from sympy import Matrix, Poly, Rational, sqrt, symbols

base = Path(__file__).resolve().parent.parent
atlas = next(path for path in (base / "rank6_atlas_crosswalk.json", base / "round6_release/rank6_atlas_crosswalk.json") if path.exists())
rows = json.loads(atlas.read_text())
x = symbols("x")


def subrings(r):
    n, dual = r["N"], r["dual"]
    names = set()
    for a, b in combinations(range(1, 6), 2):
        sub = {0, a, b}
        if any(dual[i] not in sub or any(n[i][j][k] for j in sub for k in set(range(6)) - sub) for i in sub):
            continue
        invertibles = sub.intersection(r["invertible_basis"])
        if len(invertibles) == 3:
            name = "C3"
        elif len(invertibles) == 2:
            z, = sub - invertibles
            name = {0:"Ising", 1:"S3", 2:"half-E6"}[n[z][z][z]]
        else:
            assert len(invertibles) == 1
            name = "Ad(SU(2)5)"
        names.add(name)
    return names


def dimension(r):
    n = [Matrix(m) for m in r["N"]]
    casimir = sum((n[i]*n[r['dual'][i]] for i in range(6)), Matrix.zeros(6))
    pol = casimir.charpoly(x).as_poly().sqf_part()
    (lo, hi), _ = pol.intervals(eps=Rational(1, 1000000))[-1]
    return lo, hi, pol


def run():
    by_type = {}
    aggregate = []
    for r in rows["modeled"]:
        names = subrings(r)
        if names:
            aggregate.append(r)
        for name in sorted(names):
            by_type.setdefault(name, []).append(r)
    for key, group in sorted(by_type.items()):
        print(key, len(group), [r["id"] for r in group])
    assert len(aggregate)==25 and {name:len(group) for name,group in by_type.items()} == {
        "C3":4, "Ising":7, "S3":6, "half-E6":8, "Ad(SU(2)5)":2}
    assert {r["id"] for r in aggregate if len(subrings(r))>1}=={"R6_2_14","R6_2_75"}
    print("Union",len(aggregate))
    for key, group in [("union",aggregate),("half-E6",by_type["half-E6"]),("S3",by_type["S3"])]:
        record = max(group,key=lambda r:dimension(r)[0])
        lo, hi, pol = dimension(record)
        assert all(r==record or dimension(r)[1] < lo or dimension(r)[2].gcd(pol).count_roots(lo, hi) for r in group)
        print(key,record["id"],lo,hi,pol.factor_list(),max(r["maximum_multiplicity"] for r in group))
        if key=="half-E6":
            value = (6+2*sqrt(3))*(4+2*sqrt(2))
            assert pol.eval(value).expand()==0 and lo < value and value < hi
            assert len(group)==8 and record["id"]=="R6_4_322" and max(r["maximum_multiplicity"] for r in group)==4
    for r in rows["unresolved"]:
        print(r["id"],subrings(r))


if __name__=="__main__":
    run()
