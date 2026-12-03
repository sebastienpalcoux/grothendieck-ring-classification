"""Validate both rank-six tensor archives and independently apply two categorical obstructions.

The two tests are Ostrik's d-number condition for formal codegrees and closure
under fusion subcategories together with the unrestricted rank 2–5 lists.
The enumeration supplying the archives is a separate input.
"""
from collections import Counter
from functools import lru_cache
from itertools import combinations, permutations
from pathlib import Path
import gzip
import json
import numpy as np
from sympy import Matrix, Poly, symbols

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
T = symbols("t")


def require(condition, message):
    if not condition:
        raise ValueError(message)


@lru_cache(None)
def relabellings(n):
    basis = np.arange(n**3).reshape(n,n,n)
    labels = [(0,*tail) for tail in permutations(range(1,n))]
    return np.array([basis[np.ix_(p,p,p)].ravel() for p in labels])


def canonical(tensor):
    # All entries of our checked inputs fit in one unsigned byte.
    flat = np.asarray(tensor, dtype=np.uint8).ravel()
    return min(row.tobytes() for row in flat[relabellings(len(tensor))])


def validate(tensor, row):
    n = len(tensor)
    d = np.array(row["dual"])
    require(tensor.shape == (6,6,6) and tensor.dtype.kind in "iu" and
            tensor.min() >= 0 and tensor.max() == row["m"] <= 9, row["id"])
    eye = np.eye(n, dtype=int)
    require(np.array_equal(tensor[0],eye) and np.array_equal(tensor[:,0],eye), "unit")
    require(set(d) == set(range(n)) and np.array_equal(d[d],np.arange(n)), "duality")
    require(np.array_equal(tensor[:,:,0],eye[d]), "unit coefficient")
    require(np.array_equal(tensor.transpose(0,2,1),tensor[d]), "left reciprocity")
    require(np.array_equal(tensor.transpose(2,1,0),tensor[:,d,:]), "right reciprocity")
    require(bool(row["commutative"]) == np.array_equal(tensor,tensor.swapaxes(0,1)),
            "commutativity flag")
    left = np.einsum("ija,akl->ijkl",tensor,tensor)
    right = np.einsum("jka,ial->ijkl",tensor,tensor)
    require(np.array_equal(left,right), "associativity: "+row["id"])


def small_models():
    small = {r:set() for r in range(2,6)}
    for m in (0,1):
        small[2].add(canonical([[[1,0],[0,1]],[[0,1],[1,m]]]))
    # Rank 3: cyclic group, Ising, Rep(S3), half-E6, adjoint SU(2) at level 5.
    unit = np.eye(3,dtype=int)
    rules = [([0,0,1],[1,0,0],[0,1,0]), ([1,1,1],[0,1,1],[1,1,0])]
    rules.extend(([1,0,0],[0,0,1],[1,1,m]) for m in range(3))
    for a,b,c in rules:
        ring=np.zeros((3,3,3),dtype=int)
        ring[0]=ring[:,0]=unit
        ring[1,1],ring[1,2],ring[2,1],ring[2,2]=a,b,b,c
        small[3].add(canonical(ring))
    for record in json.loads((HERE/"lower_rank_positive_models.json").read_text()):
        ring=record["tensor"]
        small[len(ring)].add(canonical(ring))
    require([len(small[n]) for n in range(2,6)] == [2,5,15,17],"small rank inputs")
    return small


def subring_witness(tensor,duals,small):
    # Test all 30 proper nonunit subsets containing the unit; stop on an obstruction.
    support = np.sum((tensor != 0) * (1 << np.arange(6)),axis=2)
    for n in range(2,6):
        for tail in combinations(range(1,6),n-1):
            p=(0,*tail); mask=sum(1 << i for i in p)
            if any(duals[i] not in p for i in tail):
                continue
            if any(int(support[i,j]) & ~mask for i in tail for j in tail):
                continue
            if canonical(tensor[np.ix_(p,p,p)]) not in small[n]:
                return n
    return 0


@lru_cache(maxsize=None)
def bad_codegree(casimir):
    coeff = Matrix(6,6,casimir).charpoly(T).all_coeffs()
    polynomial = Poly.from_list(coeff, T)
    for factor,_ in polynomial.factor_list()[1]:
        a=list(map(int,factor.all_coeffs()))
        n=len(a)-1
        require(a[0]==1 and a[-1]!=0,"unexpected Casimir factor")
        if any(pow(c,n) % abs(a[-1])**j for j,c in enumerate(a[1:],1)):
            return True
    return False


def main():
    with gzip.open(ROOT/"census/census_through9.json.gz","rt") as stream:
        rows=json.load(stream)
    with gzip.open(ROOT/"certification/inherited/decisions_through9_20261029.json.gz","rt") as stream:
        ledger={r["id"]:r for r in json.load(stream)}
    require(len(rows)==len(ledger)==25421,"census size")
    registry=small_models(); seen={}; allocated=Counter(); filters=Counter()
    by_rank=Counter(); bands=Counter(); residual=[]; union=set()
    for row in rows:
        name=row["id"];tensor=np.asarray(row["N"])
        validate(tensor,row)
        key=canonical(tensor)
        require(key not in seen,"based-isomorphic duplicate: "+name)
        seen[key]=name;bands[int(tensor.max())]+=1
        casimir=(tensor @ tensor.transpose(0,2,1)).sum(axis=0)
        dnum=bad_codegree(tuple(map(int,casimir.ravel())))
        rank=subring_witness(tensor,row["dual"],registry)
        if rank:by_rank[rank]+=1
        filters["d-number"]+=int(dnum)
        filters["proper subring"]+=int(rank!=0)
        filters["both"]+=int(dnum and rank!=0)
        if dnum or rank:
            require(ledger[name]["status"]=="excluded","obstruction for recorded model: "+name)
            allocated[ledger[name]["certificate"]["kind"]]+=1
            union.add(name)
        elif ledger[name]["status"]=="excluded":
            residual.append(name)
        kind=ledger[name].get("certificate",{}).get("kind")
        if kind=="dnumber": require(dnum,"missing d-number exclusion: "+name)
        if kind in ("rank_two","lower_rank_subring","rank3_c2_neargroup_subring"):
            require(rank!=0,"missing subring exclusion: "+name)
    # No hash or stored permutation is used in comparing the original archive.
    found=set()
    with gzip.open(ROOT/"census/rank6_tables.txt.gz","rt") as stream:
        for line in stream:
            tensor=np.array(json.loads(line.translate(str.maketrans("{}","[]"))))
            require(tensor.shape==(6,6,6) and tensor.dtype.kind in "iu" and
                    0<=tensor.min()<=tensor.max()<=9,"source format")
            k=canonical(tensor)
            require(k in seen and k not in found,"archive mismatch")
            found.add(k)
    require(found==seen.keys(),"missing source class")
    require(len(union)+len(residual)==25362,"ledger coverage")
    print(json.dumps({"based_rings":len(rows),"all_associativity_entries":len(rows)*6**4,
                      "distinct_up_to_unit_preserving_permutation":len(seen),
                      "raw_archive_classes_matched":len(found),"multiplicity_bands":dict(sorted(bands.items())),
                      "obstructions":dict(filters),"first_subring_witness_by_rank":dict(sorted(by_rank.items())),
                      "excluded_by_the_two_tests":len(union),"other_recorded_exclusions":len(residual),
                      "historical_certificate_types_covered":dict(sorted(allocated.items())),
                      "other_excluded_ids":sorted(residual)},indent=2))


if __name__=="__main__":
    main()
