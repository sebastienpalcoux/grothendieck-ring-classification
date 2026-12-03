from pathlib import Path
import sys
from paths import HERE
from functools import cache
from sympy import divisors, factorint, Poly, Symbol
from verify_quartic_gap import normalized,two_rat
from verify_quartic_600 import square,contains,test,field_sieve,groups,recip,times,val,sub,T,partitions
from fractions import Fraction as F
from math import gcd,prod
X=Symbol('x')
@cache
def rootpart(n,k):
    return prod(p**(e//k) for p,e in factorint(n).items())
@cache
def flags(A,B,C):
    step=1
    for p,e in factorint(A).items():
        def truncated(v):
            k=0
            while k<4*e and v%p==0:k+=1;v//=p
            return k
        step*=p**(e-min(e,truncated(C)//4,truncated(B)//2))
    return step
