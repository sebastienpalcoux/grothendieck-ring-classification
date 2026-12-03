"""Complex diamond enclosures using scaled integer midpoints and radii."""
from fractions import Fraction
from math import isqrt
from functools import cache
BITS=160
UNIT=1<<BITS
def ceildiv(a,b):return -((-a)//b)
class Ball:
 __slots__=['a','b','r']
 def __init__(self,a,b,r):self.a=a;self.b=b;self.r=r
 def __add__(x,y):
  if not isinstance(y,Ball):y=rat(y)
  return Ball(x.a+y.a,x.b+y.b,x.r+y.r)
 __radd__=__add__
 def __neg__(x):return Ball(-x.a,-x.b,x.r)
 def __sub__(x,y):return x+-y
 def __mul__(x,y):
  if not isinstance(y,Ball):y=rat(y)
  if x.exactzero() or y.exactzero():return zero
  return Ball((x.a*y.a-x.b*y.b)>>BITS,(x.a*y.b+x.b*y.a)>>BITS,
   ceildiv((abs(x.a)+abs(x.b))*y.r+(abs(y.a)+abs(y.b))*x.r+x.r*y.r,UNIT)+2)
 __rmul__=__mul__
 def conj(x):return Ball(x.a,-x.b,x.r)
 def exactzero(x):return x.a==x.b==x.r==0
 def norm(x):return abs(x.a)+abs(x.b)+x.r
zero=Ball(0,0,0);ii=Ball(0,UNIT,0)
@cache
def rat(x):
 q=Fraction(x)*UNIT;v=q.numerator//q.denominator
 return Ball(v,0,int(q.denominator!=1))
def root(x):
 assert x.b==0 and x.a-x.r>0
 lo=isqrt((x.a-x.r)*UNIT);hi=isqrt((x.a+x.r)*UNIT)+1
 return Ball(lo,0,hi-lo)
s2=root(rat(2));s3=root(rat(3));sk=[rat(1),s2,s3,s2*s3]
@cache
def biquad(q):return sum((rat(v)*s for v,s in zip(q,sk)),zero)
from r9_bridge_constants import E, wzw
def enc(t):
 def part(obj):return sum((biquad(q)*(root(biquad(E.F.prod[k])) if k else rat(1)) for k,q in obj.items()),zero)
 return part(t[0])+ii*part(t[1])
@cache
def Fs(*args):return enc(E.fs(*args))
@cache
def RR(*args):return enc(wzw(*args))
class Sparse:
 def __init__(self,rows=()):self.d=dict(rows)
 def adj(self):return Sparse(((c,r),v.conj()) for (r,c),v in self.d.items())
 def __matmul__(self,g):
  G={};d={}
  for (r,c),v in g.d.items():G.setdefault(r,[]).append((c,v))
  for (r,s),v in self.d.items():
   for c,w in G.get(s,()):d[r,c]=d.get((r,c),zero)+v*w
  return Sparse(d.items())
 def __mul__(self,sca):return Sparse((k,v*sca) for k,v in self.d.items())
 def __add__(self,g):
  d=self.d.copy()
  for k,z in g.d.items():d[k]=d.get(k,zero)+z
  return Sparse(d.items())
