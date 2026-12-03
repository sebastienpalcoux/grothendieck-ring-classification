"""Exact replay of the multiplicity-sixteen half-E6 fusion category.

Requires Python, NumPy and SymPy. Place r9_half_associators.json next to this
script and run python r9_verify_half_realization.py. Indices and coefficient
orientations follow the manuscript's half-E6 associator construction.
"""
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
def rootpart(i):return scale(radical(rads[abs(i)]),1 if i>=0 else -1)
# Positive bases for SU(2)_10 and SU(2)_2 quantum integers.
def dint(x):return (x,0,0,0)
def qint(k,n):
 return ints[k][n] if 0<=n<len(ints[k]) else ZERO
s15=sc(sub(mul(TWO,THREE),TWO),Q(1,4));c15=sc(add(mul(TWO,THREE),TWO),Q(1,4))
ints={10:[ZERO,ONE],2:[ZERO,ONE]}
for k,y in ((10,sc(c15,2)),(2,TWO)):
 for p in range(k):ints[k].append(sub(mul(y,ints[k][-1]),ints[k][-2]))
def kprod(xs):
 v=ONE
 for x in xs:v=mul(v,x)
 return v
@cache
def qfac(k,n):
 return kprod(qint(k,j) for j in range(1,n+1)) if n<=k+1 else ZERO
@cache
def fusion(k,a,b):return tuple(range(abs(a-b),min(a+b,2*k-a-b)+1,2))
@cache
def six(k,a,b,c,d,e,f):
 if e not in fusion(k,a,b) or d not in fusion(k,e,c) or f not in fusion(k,b,c) or d not in fusion(k,a,f):return {}
 def tri(i,j,h):
  return div(kprod(qfac(k,m) for m in ((i+j-h)//2,(i-j+h)//2,(-i+j+h)//2)),qfac(k,(i+j+h)//2+1))
 u=[(a+b+e)//2,(c+d+e)//2,(a+d+f)//2,(b+c+f)//2]
 v=[(a+b+c+d)//2,(a+c+e+f)//2,(b+d+e+f)//2]
 q=ZERO
 for j in range(max(u),min(v)+1):
  q=add(q,sc(div(qfac(k,j+1),kprod([qfac(k,j-x) for x in u]+[qfac(k,y-j) for y in v])),(-1)**j))
 rad=kprod([qint(k,e+1),qint(k,f+1),tri(a,b,e),tri(c,d,e),tri(a,d,f),tri(b,c,f)])
 return times(base(sc(q,(-1)**((a+b+c+d)//2))),radical(rad)) if any(q) else {}
inp=json.loads(Path(__file__).with_name('r9_half_associators.json').read_text())
rads=[ZERO]+[sc(tuple(v[:4]),Q(1,v[4])) for v in inp['radicands'][1:]]
# Complex elements as pairs of exact real radical elements.
def real(a):return a,{}
def ci(a):return {},a
def cplus(a,b):return plus(a[0],b[0]),plus(a[1],b[1])
def cmul(a,b):
 return plus(times(a[0],b[0]),scale(times(a[1],b[1]),-1)),plus(times(a[0],b[1]),times(a[1],b[0]))
def conj(a):return a[0],scale(a[1],-1)
def csc(a,t):return scale(a[0],t),scale(a[1],t)
one=real(base(ONE));zero=real({});mi=csc(ci(base(ONE)),-1)
# Root of order 48 represented by the positive square root of (1+-cos(pi/12))/2.
rt=radical(sc(add(ONE,c15),Q(1,2))),radical(sc(sub(ONE,c15),Q(1,2)))
roots=[one]
for _ in range(47):roots.append(cmul(roots[-1],rt))
assert cmul(roots[-1],rt)==one
P=(2,9);jset=(0,1,5,6,7,8)
Z=(0,0);J=(10,2)
labs={0:Z,1:(0,2),2:(1,1),3:(5,1),4:(5,1),5:(2,0),6:(2,2),7:(4,2),8:(4,0),9:(3,1)}
@cache
def of(a,b):return tuple(product(fusion(10,a[0],b[0]),fusion(2,a[1],b[1])))
def g(x,n):return (10-x[0],2-x[1]) if n%2 else x
@cache
def fs(a,b,c,d,e,f):return real(times(six(10,a[0],b[0],c[0],d[0],e[0],f[0]),six(2,a[1],b[1],c[1],d[1],e[1],f[1])))
def jr(a):
 v,w=a
 return roots[(12*v+12*w)%48] # (-1)^v e^-i(pi/2)v = i^v, and i^w in Spin(11)_1.
@cache
def tensor_phase(side,g0,h,t,p,l):
 if not g0:return one
 top=g(t,h+g0)
 sg=fs(J,J,t,t,Z,g(t,1)) if h else one
 if side==0:return cmul(sg,fs(J,l,p,top,g(l,1),g(t,h)))
 return cmul(cmul(sg,fs(J,p,l,top,g(p,1),g(t,h))),cmul(jr(p),fs(p,J,l,top,g(p,1),g(l,1))))
@cache
def two(k):return tuple((i,j,h) for i,j in product(P,repeat=2) for h in range(2) if g(labs[k],h) in of(labs[i],labs[j]))
def cbraid(i,j,k0):
 x=labs[i][0];y=labs[j][0];c,t=k0
 # Both odd labels share the Ising sigma: inverse Spin(5)_1 R on 1,psi is -z^15 times 1,-i.
 e=(c*(c+2)-x*(x+2)-y*(y+2))
 assert e%2==0
 return roots[(24*((x+y-c)//2)+e//2+24+15-(12 if t==2 else 0))%48]
def zmat(n):return [[zero for j in range(n)] for i in range(n)]
def blocks_exact(t0,B):
 t=labs[t0];paths=[[],[]]
 for k in jset:
  l=labs[k]
  for q in P:
   p=labs[q]
   for h in range(2):
    if g(t,h) not in of(l,p):continue
    if t0 in (3,4) and h:continue
    for i,j,g0 in two(k):
     for side,tup in enumerate([(i,j,q),(q,i,j)]):
      ph=tensor_phase(side,g0,h,t,p,l)
      if t0==4 and g0:ph=csc(ph,-1)
      paths[side].append((tup,g(l,g0),g(t,g0+h),ph,k,(q,h),(i,j,g0)))
 n=len(paths[0]);s=int(t0 in P);n+=2*s
 L,Qm,C,Jm=[zmat(n) for _ in range(4)]
 if s:
  L[1][1]=roots[28] if t0==2 else one;Qm[0][0]=one
  Jm[0][1]=Jm[1][0]=one
  C[0][0]=C[1][1]=one
 for i,(kl,zl,dt,lp,*_) in enumerate(paths[0]):
  for j,(kr,zr,dr,rp,*_) in enumerate(paths[1]):
   if kl!=kr or dt!=dr:continue
   a,b,c=map(labs.get,kl)
   C[j+2*s][i+2*s]=cmul(cmul(lp,conj(rp)),fs(a,b,c,dt,zl,zr))
 for k in jset:
  for side,ps in enumerate(paths):
   bs=sorted(set(v[5] for v in ps if v[4]==k))
   for beta in bs:
    rows=[j+2*s for j,v in enumerate(ps) if v[4]==k and v[5]==beta]
    assert [ps[i-2*s][-1] for i in rows]==list(two(k))
    if side==0:
     for j,(x,y,h) in enumerate(two(k)):
      row=rows[two(k).index((y,x,h))]
      Jm[row][rows[j]]=cbraid(x,y,g(labs[k],h))
    if k==0 and beta==(t0,0):rows=[side]+rows
    mat=Qm if side else L
    assert len(rows)==len(B[k])
    for i,u in enumerate(rows):
     for j,v in enumerate(rows):mat[u][v]=B[k][i][j]
 return (L,Qm,C,Jm)
def makeall():
 B={k:[[(rootpart(i),rootpart(j)) for i,j in row] for row in m] for k,m in zip(jset,inp['matrices'])}
 return B,{t:blocks_exact(t,B) for t in (2,3,4,9)}


import numpy as np
import sympy as sp
from fractions import Fraction
from math import prod,lcm,ceil,isqrt
from itertools import product
B,ms=makeall()
G=F.gens
L=lcm(*(Fraction(v).denominator for a in F.prod for v in a))
base_d=lcm(*(Fraction(y).denominator for al in ms.values() for x in al for row in x for r,i in row for part in [r,i] for v in part.values() for y in v))
def absK(a):
 return abs(a[0])+2*abs(a[1])+2*abs(a[2])+3*abs(a[3])
def xbound(z):
 return sum(ceil(absK(v))*max(1,1+isqrt(ceil(absK(F.prod[k])))) for scalar in z for k,v in scalar.items())
D=L*base_d;H=max(xbound(z) for al in ms.values() for xx in al for row in xx for z in row)
# Exact nonzero norm of any cleared identity has absolute value at most bound.
w=46;N=2*4*len(F.prod)
bound=2*(D*w*max(2,H))**7
print('Extension degree',N,'common denominator',D,'conjugate entry bound',H,
      'cleared identity bound in bits',bound.bit_length(),flush=True)
expected=dint(2)
for term in (TWO,THREE,mul(TWO,THREE)):expected=add(expected,term)
u=B[0][0][0]
assert u[1]=={} and times(times(u[0],u[0]),base(mul(expected,expected)))==base(ONE)
assert sgn(next(iter(u[0].values())))>0
def toint(a,d):return tuple(int(Fraction(t)*d) for t in a)
gi=[toint(a,L) for a in G]
def bs(p):
 inv=pow(L,-1,p)
 v2=sp.sqrt_mod(2,p);v3=sp.sqrt_mod(3,p)
 out=[]
 for x,y in product([v2,p-v2],[v3,p-v3]):
  b=np.array([1,x,y,x*y%p],dtype='int64')
  vals=[int(a@b%p)*inv%p for a in np.array(gi,dtype='int64')]
  if all(pow(n,(p-1)//2,p)==1 for n in vals):out.append((b,vals))
 return out
def adj(m,pairs):return m[pairs].transpose(0,2,1)
def scale_coef(z):
 arr=np.zeros(N,dtype='int64')
 for i,part in enumerate(z):
  for k,v in part.items():
   vals=toint(v,base_d)
   assert all(x==Fraction(y)*base_d for x,y in zip(vals,v))
   arr[(i*len(F.prod)+k)*4:(i*len(F.prod)+k)*4+4]=vals
 return arr
def coeff(X):return np.array([[scale_coef(z) for z in row] for row in X])
def enc():
 # use all unknown and known matrices in the same denominator/height bound
 out={};small={}
 for t,xs in ms.items():out[t]=[coeff(xx) for xx in xs]
 for k in jset:
  b=B[k];d=zmat(len(b));c=zmat(len(b));off=int(k==0)
  if off:c[0][0]=d[0][0]=one
  for i,(x,y,h) in enumerate(two(k)):
   d[i+off][i+off]=roots[28] if y==2 else one
   j=two(k).index((y,x,h))
   c[j+off][i+off]=cbraid(x,y,g(labs[k],h))
  small[k]=[coeff(m) for m in [b,c,d]]
  assert max(xbound(z) for m in [b,c,d] for row in m for z in row)<=H
 return out,small
def basis(p,data):
 rr=[];pairs=[];ii=int(sp.sqrt_mod(p-1,p))
 for b,vals in data:
  gg=[int(sp.sqrt_mod(v,p)) for v in vals]
  for signs in product([1,-1],repeat=len(gg)):
   h=[1]
   for s,g in zip(signs,gg):h+= [(s*g*y)%p for y in h]
   d=(np.array(h,dtype='int64')[:,None]*b%p).ravel()
   rr.extend([np.r_[d,d*ii%p],np.r_[d,-d*ii%p]])
   pairs.extend([len(rr)-1,len(rr)-2])
 return np.array(rr,dtype='int64'),pairs
def test(p,data,out,small):
 R,pairs=basis(p,data);assert R.shape==(N,N)
 assert max(int(np.max(np.abs(m))) for seq in list(out.values())+list(small.values()) for m in seq)*N*p<2**63
 assert 46*p*p<2**63 and p*(p-1)<2**63
 iden=pow(base_d,-1,p)
 def ev(Y):return np.moveaxis((Y@R.T%p)*iden%p,-1,0)
 for k,(bc,cc,dd) in small.items():
  b,c,d=map(ev,(bc,cc,dd));I=np.eye(b.shape[1],dtype='int64')
  assert not ((b@adj(b,pairs)%p-I)%p).any()
  assert not ((b@d%p@b%p-d@c%p@d%p)%p).any()
 for t,matrices in out.items():
  l,q,u,j=[ev(v) for v in matrices]
  I=np.eye(l.shape[1],dtype='int64')
  assert not ((u@adj(u,pairs)-I)%p).any()
  q=adj(u,pairs)@q%p@u%p
  assert not ((l@q%p@l%p-q@j%p@q%p)%p).any(),(p,t)
if __name__=='__main__':
 out,small=enc();mod=1;pp=[]
 for p in range(1000033,10**7,48):
  if not sp.isprime(p):continue
  evs=bs(p)
  if len(evs)!=4:continue
  test(p,evs,out,small)
  pp.append(p);mod*=p
  print('verified',p,'combined bits',mod.bit_length(),flush=True)
  if mod>bound:break
 assert mod>bound
 print('Exact pentagon proof COMPLETE',pp, 'single conjugate bound', bound.bit_length(),flush=True)
