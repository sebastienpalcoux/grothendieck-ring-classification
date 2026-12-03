"""Exact quartic spectrum sieve at 600 < FPdim <= 1650. Requires SymPy."""
from fractions import Fraction as F
from math import isqrt,prod
from functools import cache
from collections import defaultdict
from itertools import product
from sympy import factorint,Poly,Symbol

from verify_quartic_600 import square, contains, moment_sieve, field_sieve

def normalized(upper, other):
 maximum_trace=upper+3*other
 found=set()
 for A in range(5,maximum_trace+1):
  primes=factorint(A)
  for ls in product(*(range(4*e+1) for e in primes.values())):
   C=prod(p**e for p,e in zip(primes,ls))
   if not 16*A<=C<=upper*other**3:continue
   step=prod(p**((e+1)//2) for p,e in zip(primes,ls))
   lower=2*isqrt(C);pair_limit=min(A*A//4,C//4+4,upper*other+other*other)
   def add(B,R,L):
    xy=B-R
    uv=xy*xy-4*A*C+4*xy*R+16*C
    if xy<=0 or 4*xy>A*A or uv<=0 or A*A-2*xy-4*R<=0:return
    if not(square(uv) or square(uv*L)):return
    if not contains((A,B,C,C),upper):return
    found.add((A,B,C))
   if C==A*A:
    for B in range(3*A,(A*A//4+2*A)//A*A+1,A):
     R=2*A;L=A*A-4*(B-R)
     if L<=0 or square(L):continue
     add(B,R,L)
   for R in range(((lower+step-1)//step)*step,pair_limit+1,step):
    L=R*R-4*C
    if L<=0 or square(L):continue
    num=C*(A*R-C-A*A)
    if num<=0 or num%L:continue
    B=R+num//L
    if B*B%C:continue
    add(B,R,L)
 return found
@cache
def two_rat(mass,upper):
 def go():
  for a in range(max(3,int(1/mass)+1),min(upper,int(2/mass))+1):
   b=1/(mass-F(1,a))
   if b.denominator==1 and a<=b<=upper:yield a,int(b)
 return tuple(go())
@cache
def two_quad(mass,upper):
 # f+f'=M, ff'=M/mass, and (f+f')²/(ff')=M*mass in Z.
 a,b=mass.numerator,mass.denominator
 out=[]
 for M in range(b,2*upper+1,b):
  N=F(M)/mass
  if N.denominator!=1:continue
  N=int(N);dd=M*M-4*N
  if dd<=0 or square(dd) or M>2*upper or upper**2-M*upper+N<0:continue
  out.append((M,N))
 return tuple(out)
def scaled_spectra(lower=600,upper=1650,other=41):
 maximum_trace=upper+3*other
 ns=normalized(upper,other);print('normalized',len(ns),flush=True)
 X=Symbol('x');g={}
 for A,B,C in ns:
  if not Poly(X**4-A*X**3+B*X**2-C*X+C,X).is_irreducible:continue
  ds=[]
  for M in range(A+1,min(maximum_trace+1,2*A+1)):
   if (M*M*B)%(A*A) or (M**3*C)%(A**3) or (M**4*C)%(A**4):continue
   P=(M,M*M*B//(A*A),M**3*C//(A**3),M**4*C//(A**4))
   if not contains(P,upper) or contains(P,lower):continue
   # α=sD integral; D/Q divides D in the integral basis at any rational f.
   mass=1-F(A,M)
   rr=[ll for ll in two_rat(mass,upper) if all(all(i%(f**(j+1))==0 for j,i in enumerate(P)) for f in ll)]
   qq=[ll for ll in two_quad(mass,upper) if P[-1]%(ll[1]**2)==0]
   if rr or qq:ds.append((P,rr,qq))
  if ds:g[(A,B,C)]=ds
 print('normalized surviving',len(g),'scaled',sum(len(v) for v in g.values()),flush=True)
 return g

if __name__ == '__main__':
    records = field_sieve(moment_sieve(scaled_spectra()))
    assert len(records) == 2
    assert { (p, tuple(rr or ()), qq, gi, flip) for _,p,rr,qq,gi,flip,_ in records } == {
        ((840,20400,144000,288000), (), (10,20), 1, (True,False,True)),
        ((1400,25760,156800,313600), ((4,4),), None, 0, (False,False,False)),
    }
