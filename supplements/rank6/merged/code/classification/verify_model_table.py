"""Check all rank-six tensors, their distinctions, and the counts by global degree."""
from collections import Counter
from fractions import Fraction
from itertools import permutations, product
from pathlib import Path
import json
from sympy import Matrix, Rational, zeros

def canonical(tensor):
    return min(tuple(tensor[p[i]][p[j]][p[k]] for i,j,k in product(range(6),repeat=3))
               for tail in permutations(range(1,6)) for p in ((0,)+tail,))

def main():
    root=Path(__file__).resolve().parent.parent
    records=json.loads((root/'rank6_models.json').read_text())['rings']
    keys=set()
    counts=Counter()
    multiplicities=Counter()
    nonselfdual=0
    for r in records:
        tensor=r['N']
        mats=[Matrix(m) for m in tensor]
        assert mats[0]==Matrix.eye(6) and all(mats[i][0,j]==int(i==j) for i in range(6) for j in range(6))
        assert all(n>=0 for m in mats for n in m)
        # The row convention is (N_i)_{jk}=N_{ij}^k, hence right-to-left multiplication.
        for i,j in product(range(6),repeat=2):
            assert mats[j]*mats[i] == sum((mats[i][j,k]*mats[k] for k in range(6)),zeros(6))
        dual=[] 
        for i in range(6):
            matches=[j for j in range(6) if tensor[i][j][0]]
            assert len(matches)==1 and tensor[i][matches[0]][0]==1
            dual.append(matches[0]);assert mats[matches[0]]==mats[i].T
        nonselfdual+=int(dual!=list(range(6)))
        mu=max(max(m) for m in mats)
        assert mu==r['maximum_multiplicity']
        multiplicities[mu]+=1
        pol=sum((m*m.T for m in mats),zeros(6)).charpoly().as_poly()
        intervals=[(pair[0],pair[1],fac.degree()) for fac,_ in pol.factor_list()[1]
                   for pair,_ in fac.intervals(eps=Rational(1,10**9))]
        lo,hi,degree=max(intervals,key=lambda row:row[1])
        assert all(hi0<lo for lo0,hi0,d0 in intervals if (lo0,hi0,d0)!=(lo,hi,degree))
        counts[degree]+=1
        shown=Fraction(r['displayed_dimension'])
        assert abs(Fraction(lo)-shown)<=Fraction(1,200) and abs(Fraction(hi)-shown)<=Fraction(1,200),(r['atlas_id'],shown,lo,hi)
        assert hi<1650 and mu<=40
        if r['atlas_id']=='C5+40':
            variable=pol.gens[0]
            assert pol.as_expr()==((variable-5)**4*(variable**2-1620*variable+8100)).expand()
            assert lo>600 and mu==40
        else:
            assert hi<600 and mu<=16
        key=canonical(tensor)
        assert key not in keys
        keys.add(key)
    assert len(keys)==61 and nonselfdual==24
    assert counts=={1:21,2:27,3:4,4:7,6:2}
    assert multiplicities=={1:21,2:22,3:3,4:6,5:1,6:3,7:2,8:1,16:1,40:1}
    print('All 61 distinct based rings and displayed dimensions verified, including 24 with a non-self-dual simple.')
    print('Realized counts by global dimension degree:',sorted(counts.items()))
if __name__=='__main__':
    main()
