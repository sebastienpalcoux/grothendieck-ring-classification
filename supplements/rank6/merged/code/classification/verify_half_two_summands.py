"""Two-summand algebra tests for the rank-22 supermodular datum."""
from fractions import Fraction
from itertools import combinations, product
from math import isqrt
import sympy as sp
from verify_ising_boundary import *

even=np.flatnonzero(X[6]==X[0]).tolist()
positive=np.flatnonzero(lag).tolist()
assert positive==[0,1,8,9,16,17]
local={
    1:[((0,1),one),((6,7),one),((8,9),one),((2,3),one),
       ((4,5),s2),((10,11),s2)],
    8:[((0,8),one),((2,6),one),((30,32),one+s3),((31,33),one+s3),
       ((1,9),2*one+s3),((3,7),2*one+s3)]
}
for boson,sizes in [(1,4*one),(8,6*one+2*s3)]:
    algebra=one+dC[boson]
    matches=[]
    for nobj in range(6):
        for tail in combinations(positive[1:],nobj):
            vec=dC[[0,*tail]].sum(axis=0)
            if np.array_equal(mul(vec,sizes),Ds):
                matches.append(tail)
    assert matches==[(boson,)]
    mat=sp.Matrix((np.eye(40,dtype=int)+F[boson])[np.ix_(even,even)])
    pivots=list(mat.rref()[1])
    minor=mat[pivots,pivots].inv()
    reconstruct=mat[:,pivots]*minor
    expected={pair:dim for pair,dim in local[boson]}
    found=set()
    for phase in sorted(set(exps[even])):
        indices=[i for i,j in enumerate(even) if exps[j]==phase]
        ranges=[range(isqrt(int(mat[i,i]))+1) for i in indices]
        for entries in product(*ranges):
            if not any(entries):continue
            vec=sp.zeros(len(even),1)
            for i,a in zip(indices,entries):
                vec[i]=a
            part=vec[pivots,:]
            if reconstruct*part!=vec:continue
            norm=(part.T*minor*part)[0]
            if norm>1:continue
            labels=tuple(even[i] for i,v in enumerate(vec) for _ in range(int(v)))
            assert norm==1 and labels in expected
            assert np.array_equal(dC[list(labels)].sum(axis=0),mul(expected[labels],algebra))
            found.add(labels)
    assert found==expected.keys()
    dim=sum(mul(a,a)for a in expected.values())
    assert np.array_equal(2*mul(dim,mul(algebra,algebra)),mul(Ds,Ds))
    print(f'Boson {boson}: exactly six twist-homogeneous integral columns, all with projection length one.')

# Traces of transposition and three-cycle on a vacuum trivalent coupling.
for boson,expected in [(1,(6,3,4)),(8,(2,0,0))]:
    traces=[]
    for degree,insertion in [(2,boson),(3,0)]:
        left=[mul(E[insertion,i],roots[degree*exps[i]%48]) for i in range(40)]
        right=[mul(E[0,i],roots[-degree*exps[i]%48]) for i in range(40)]
        acc=sum(int(F[i,j,boson])*mul(left[i],right[j]) for i,j in product(range(40),repeat=2))
        assert not any(acc[1:]) and int(acc[0])%(48**2)==0
        traces.append(int(acc[0])//48**2)
    n=int(F[boson,boson,boson]);x,y=traces
    assert (n+3*x+2*y,n-3*x+2*y,2*(n-y))==tuple(6*a for a in expected)
    print(f'Boson {boson}: invariant cubic dimension {expected[0]}, S3 traces {traces}.')
