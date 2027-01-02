"""A second last-codegree proof by trial division of T_n-2.
No factor table, primality certificates or integer-factorization library.
The input is the finite set of record/index pairs after the product bound.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from math import prod,isqrt
from itertools import product
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from one_frames import sw
import tail as ref
@cache
def minus(c,n):
    assert c in (5,8) and n%2==0 and n>=2
    # w^2=u, w^2=aw+1 for a=1,2. Let w^m=P_m w+P_{m-1}.
    a=1 if c==5 else 2
    x,y=0,1
    for _ in range(n//2):x,y=y,x+a*y
    z=2*y-a*x
    T,X=sw.TC(c,n)[0:2]
    assert T-2==c*(x*z)**2 and T+2==X*X
    e=Counter()
    for q,b in ((c,1),(x,2),(z,2)):
        # Ordinary trial division, including proof of the final cofactor.
        for p,j in sw.prime_parts(q):e[p]+=b*j
    assert prod(p**j for p,j in e.items())==T-2
    return T,X,e
@cache
def multiples(c,n,C):
    T,X,e=minus(c,n)
    for p in list(e):
        assert C%(p*p)
    assert prod(p for p in e if C%p==0)==C
    # all k=C w^2 | T-2
    vals=[C]
    for p,j in e.items():
        vals=[k*p**(2*l) for k in vals for l in range((j-int(C%p==0))//2+1)]
    assert len(vals)==len(set(vals))
    return tuple(k for k in vals if k>=3000)
@cache
def solve(c,n,a,b,C):
    T,X,e=minus(c,n)
    candidates=multiples(c,n,C)
    out=[k for k in candidates if b*X%(a*k-b)==0]
    return len(candidates),tuple(out)
def verify(queue):
    cover=sorted({(r[0],n) for r,n in queue})
    assert len(cover)==47
    print('Traces',len(cover),'max prime in T_n-2',max(max(minus(c,n)[2]) for c,n in cover))
    cnt=Counter()
    seen=set()
    short=[]
    for (c,fs,fac,e,C,t,w),n in queue:
        s0=1-sum(Q(1,f) for f in fs)
        a,b=s0.numerator,s0.denominator
        cnt['records and indices']+=1
        z,X=solve(c,n,a,b,C)
        cnt['all possible k with repetitions']+=z
        if (c,n,a,b,C) not in seen:
            cnt['different scalar problems']+=1
            cnt['k tests']+=z
            seen.add((c,n,a,b,C))
        for k in X:
            assert (c,fs,C,k)==(5,(4,5,8,20),10,9000)
            assert k%125==0 and k%625
            short.append((n,k))
    print('Trial division of T_n-2',dict(cnt))
    print('Before the five-adic test',sorted(short))
    assert sorted(short)==[(60,9000)]*2+[(180,9000)]*2
if __name__=='__main__':verify(ref.search()[2])
