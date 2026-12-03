"""The odd square test at rational profile (4,b) and J=(15+3 sqrt(5))/2."""
from functools import lru_cache
from itertools import combinations,product
from math import isqrt
from fractions import Fraction as F
import sympy as sp

def dot(x,y):return sum(a*b for a,b in zip(x,y))
@lru_cache(None)
def shell(n,k):
    if n<0:return []
    if k==0:return [()] if n==0 else []
    return [(i,)+v for i in range(-isqrt(n),isqrt(n)+1) for v in shell(n-i*i,k-1)]
def positive(A,B,C):
    M=sp.Matrix([A,B,C]);target=-M*sp.ones(6,1)
    # d0=1, di>=1. A basic feasible solution uses at most three columns.
    for ids in combinations(range(1,6),3):
        S=M[:,list(ids)]
        if S.det() and min(S.inv()*target)>=0:return True
    return False
def frames():
    raw=set()
    for aa in shell(2,5):
        A=(1,)+aa
        for bb in shell(3,5):
            B=(0,)+bb
            if dot(A,B):continue
            for cc in shell(3,5):
                C=(1,)+cc
                if dot(C,A) or dot(C,B):continue
                raw.add(tuple(sorted(zip(aa,bb,cc))))
    for row in sorted(raw):
        A,B,C=zip((1,0,1),*row)
        if positive(A,B,C):yield A,B,C
def check():
    x=sp.symbols('x0:6');polynomials=set()
    for A,B,C in frames():
        for tail in product((-1,1), repeat=5):
            sig=(1,)+tail
            if dot(A,sig)!=1 or dot(B,sig)!=1:continue
            if any(s<0 and (a or b) for s,a,b in zip(sig,A,B)):continue
            equations=[x[0]-1,dot(A,x),dot(B,x),dot(C,x),dot(sig,x)-1]
            sol=next(iter(sp.linsolve(equations,x)),None)
            if not sol or any(not u.free_symbols and not u.is_Integer for u in sol):continue
            free=set.union(*(u.free_symbols for u in sol))
            assert len(free)==1
            t=next(iter(free)); polynomial=sp.Poly(dot(sol,sol),t)
            a,b,c=polynomial.all_coeffs(); delta=4*a*c-b*b
            assert sp.sqrt(a).is_Integer and b.is_Integer and delta.is_Integer
            assert 0<delta and (delta+1)/(4*sp.sqrt(a))<22
            polynomials.add((int(a),int(b),F(c)))
    expect={(16,1,F(5,2)),(16,10,F(7)),(16,22,F(13)),(16,31,F(35,2)),(64,34,F(7)),(64,94,F(37))}
    assert polynomials==expect
    print('Odd square norm polynomials:',sorted(polynomials))
if __name__=='__main__':check()
