"""Ordinary lists with three moving pairs at discriminant eight."""
from fractions import Fraction as Q
from itertools import combinations_with_replacement as reps
from math import gcd,lcm
from silverdata import C,T,M,primitive
from silvertwodirect import spectrum

def lists():
    for d in (8,10,12,14):
        for a,b in reps(range(3,71),2):
            s=Q(3,4)-Q(1,d)-Q(1,a)-Q(1,b)
            if 0<s<Q(32,100) and Q(9998,10000)*s*s+Q(1,2*a*a)+Q(1,2*b*b)<Q(124,1000):
                yield s,d,a,b

def scales(L):
    for n in range(6,121):
        P=primitive(n)
        for s,d,a,b in L:
            if P//gcd(P,s.numerator)>=2000:continue
            m,w=divmod(C[n]*s.denominator,s.numerator)
            if w or m%8:continue
            for e in range(n-2,max(n-8,4),-2):
                for q in range(1,46,2):
                    k=q*m
                    if k>=2000*C[e] or q**4+1>=q*q*T[n-e]:break
                    if k<=100000 or k%lcm(d,2*a,2*b) or pow(m,q.bit_length(),q):continue
                    if any((q*M[n]*T[n]**z+(k//(2*a)+k//(2*b))*M[1]*T[1]**z)%k for z in range(4)):continue
                    yield n,e,q,k

def run():
    L=list(lists())
    A=sorted(set(scales(L)))
    H=max(s.numerator for s,d,a,b in L)
    print("Eight, three ordinary pairs. Lists, largest numerator and scales", len(L),H,len(A))
    assert (len(L),H,len(A))==(95,263,15)
    assert not any(list(spectrum(k,n,e,q))for n,e,q,k in A)
if __name__=="__main__":
    run()