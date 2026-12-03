"""Square classes in Q(sqrt(2),sqrt(3)), using exact rational arithmetic."""
from fractions import Fraction as Q
from math import isqrt
from functools import lru_cache
import json
ns=[2,3]
def spl(a):
 m=len(a)//2;return a[:m],a[m:]
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def mul(a,b):
 if len(a)==1:return (a[0]*b[0],)
 x,y=spl(a);u,v=spl(b);n=ns[len(a).bit_length()-2];p=mul(y,v)
 return add(mul(x,u),tuple(n*q for q in p))+add(mul(x,v),mul(y,u))
def inv(a):
 if len(a)==1:return (1/a[0],)
 x,y=spl(a);n=ns[len(a).bit_length()-2]
 q=inv(add(mul(x,x),tuple(-n*v for v in mul(y,y))))
 return mul(q,x)+mul(q,tuple(-v for v in y))
def sqrt(a):
 if len(a)==1:
  v=a[0]
  if v<0:return
  p,q=isqrt(v.numerator),isqrt(v.denominator)
  if p*p*v.denominator==v.numerator*q*q:return (Q(p,q),)
  return
 u,v=spl(a);n=ns[len(a).bit_length()-2];Z=tuple(Q(0) for x in u)
 if not any(v):
  r=sqrt(u)
  if r:return r+Z
  r=sqrt(tuple(q/n for q in u))
  if r:return Z+r
  return
 nd=sqrt(add(mul(u,u),tuple(-n*w for w in mul(v,v))))
 if nd:
  for sign in (1,-1):
   w=sqrt(tuple((x+sign*y)/2 for x,y in zip(u,nd)))
   if w:
    r=w+mul(v,tuple(x/2 for x in inv(w)))
    assert mul(r,r)==a
    return r
def sign(a):
 if len(a)==1:return int(a[0]>0)-int(a[0]<0)
 u,v=spl(a);su,sv=sign(u),sign(v)
 if not su:return sv
 if not sv or su==sv:return su
 n=ns[len(a).bit_length()-2]
 return su*sign(add(mul(u,u),tuple(-n*w for w in mul(v,v))))
def positive(a):
 return tuple(sign(a)*w for w in a)
def square_basis(rad):
 unit=(Q(1),Q(0),Q(0),Q(0)); rr=[unit]; basis=[];entries=[(0,(Q(0),)*4)]
 for a in rad[1:]:
  for bits,d in enumerate(rr):
   q=sqrt(mul(a,inv(d)))
   if q:break
  else:
   bits=len(rr);rr+=[mul(a,d) for d in rr.copy()];basis.append(a);q=unit
  entries.append((bits,positive(q)))
 return basis,rr,entries
def qvec(x):return tuple(Q(v,x[4]) for v in x[:4])
