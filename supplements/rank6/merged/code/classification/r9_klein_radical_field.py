"""Exact multiquadratic extensions of Q(sqrt(2),sqrt(3)), in their positive embedding."""
from fractions import Fraction as Q
from math import isqrt
from functools import cache
from itertools import product
import json,sys
from pathlib import Path

ZERO=(0,0,0,0); ONE=(1,0,0,0); TWO=(0,1,0,0); THREE=(0,0,1,0)
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def sc(a,n):return tuple(x*n for x in a)
@cache
def mul(a,b):
 A,B,C,D=a;E,F,G,H=b
 return (A*E+2*B*F+3*C*G+6*D*H,A*F+B*E+3*(C*H+D*G),A*G+C*E+2*(B*H+D*F),A*H+D*E+B*G+C*F)
@cache
def inv(a):
 A,B,C,D=a
 x=(A,-B,C,-D);v=mul(a,x)
 y=mul(x,(v[0],0,-v[2],0));n=mul(a,y)
 assert n[1:]==(0,0,0) and n[0]
 return sc(y,Q(1,n[0]))
def div(a,b):return mul(a,inv(b))
def sgn0(x):return int(x>0)-int(x<0)
def qsgn(a,b,d):
 sa=sgn0(a);sb=sgn0(b)
 if not sa or not sb or sa==sb:return sa or sb
 return sa*sgn0(a*a-d*b*b)
@cache
def sgn(a):
 A,B,C,D=a;x=qsgn(A,B,2);y=qsgn(C,D,2)
 if not x or not y or x==y:return x or y
 return x*qsgn(A*A+2*B*B-3*C*C-6*D*D,2*A*B-6*C*D,2)
def qroot(t):
 if t<0:return None
 t=Q(t);a=isqrt(t.numerator);b=isqrt(t.denominator)
 return Q(a,b) if a*a==t.numerator and b*b==t.denominator else None
@cache
def kroot(a,n=2):
 if n==0:
  v=qroot(a[0]);return None if v is None else (v,0,0,0)
 w=(0,2,3)[n];g=2**(n-1)
 x=tuple(a[i] if i<g else 0 for i in range(4))
 y=tuple(a[i+g] if i<g else 0 for i in range(4))
 if not any(y):
  u=kroot(x,n-1)
  if u is not None:return u
  v=kroot(sc(x,Q(1,w)),n-1)
  return None if v is None else (0,)*g+v[:g]+(0,)*(4-2*g)
 t=kroot(sub(mul(x,x),sc(mul(y,y),w)),n-1)
 if t is None:return None
 for v in (add(x,t),sub(x,t)):
  u=kroot(sc(v,Q(1,2)),n-1)
  if u is None or not any(u):continue
  vi=div(y,sc(u,2));r=u[:g]+vi[:g]+(0,)*(4-2*g)
  if sgn(r)<0:r=sc(r,-1)
  assert mul(r,r)==a
  return r
 return None
# Monomials are radical square classes over Q(sqrt2,sqrt3). Their products stay single monomials.
class Field:
 def __init__(self):self.gens=[];self.prod=[ONE]
 @cache
 def root(self,a):
  assert sgn(a)>=0
  if not any(a):return (0,ZERO)
  for k,v in enumerate(self.prod):
   q=kroot(div(a,v))
   if q is not None:
    if sgn(q)<0:q=sc(q,-1)
    return (k,q)
  n=len(self.prod);self.gens.append(a);self.prod +=[mul(a,v) for v in self.prod]
  return (n,ONE)
F=Field()
def base(a):return {0:a} if any(a) else {}
def radical(a):
 i,v=F.root(a);return {i:v} if any(v) else {}
def plus(a,b):
 c=a.copy()
 for k,v in b.items():
  new=add(c.get(k,ZERO),v)
  if any(new):c[k]=new
  elif k in c:del c[k]
 return c
def scale(a,t):return {k:sc(v,t) for k,v in a.items()} if t else {}
def times(a,b):
 out={}
 for i,x in a.items():
  for j,y in b.items():
   k=i^j
   v=mul(mul(x,y),F.prod[i&j]);out[k]=add(out.get(k,ZERO),v)
 return {k:v for k,v in out.items() if any(v)}
