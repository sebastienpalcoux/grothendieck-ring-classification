"""Ordinary mass tests in a single block at eight."""
from fractions import Fraction as Q
from math import gcd

from silvertwodirect import spectrum
from silverdata import f,B,M,T,C
from silverdata import primitive
from itertools import combinations_with_replacement as reps


def ordinary():
    def sums(s,gs):
        if len(gs)==5:
            if s*s*Q(9998,10000)<Q(6,100):yield s,gs,0
            return
        for g in range(gs[-1] if gs else 8,202,2):
            if s-Q(5-len(gs),g)>=Q(245,1000):break
            yield from sums(s-Q(1,g),gs+(g,))
    yield from sums(Q(3,4),())
    for gs in reps(range(8,14,2),3):
        for j in range(2,9):
            s=Q(3,4)-sum(Q(1,g)for g in gs)-Q(1,j)
            if s*s*Q(9998,10000)+Q(1,2*j*j)<Q(6,100):yield s,gs,j

def candidates(L):
    for n in range(6,121):
        P=primitive(n)
        if P>2000*max(s.numerator for s,gs,j in L):continue
        for s,gs,j in L:
            k0,r=divmod(C[n]*s.denominator,s.numerator)
            if r or P//gcd(P,s.numerator)>=2000 or k0%f.Hn[n]:continue
            for e in range(5,n):
                for q in range(1,46):
                    k=q*k0
                    if k<=100000 or k>=2000*C[e] or 34*C[e]**2>=k*k or k%f.Hn[e] or q*B[e]%B[n]:continue
                    a=q*q*B[e]//B[n]
                    if a*a+1>=a*T[n-e]:break
                    if any(k%g for g in gs+(4,)+( (2*j,)if j else ())):continue
                    if pow(k0,q.bit_length(),q):continue
                    if any((M[n]*q*T[n]**z+(k//(2*j)*M[1]*T[1]**z if j else 0))%k for z in range(4)):continue
                    yield n,e,q,k,s,gs,j


def run():
    L=list(ordinary())
    A=sorted(set(z[:4] for z in candidates(L)))
    print("Eight, low ordinary energy in one block. Lists, maximum numerator and parameter sets",
          len(L),max(s.numerator for s,gs,j in L),len(A))
    assert all(s>0 for s,gs,j in L)
    assert not any(list(spectrum(k,n,e,q)) for n,e,q,k in A)


if __name__=="__main__":
    run()
