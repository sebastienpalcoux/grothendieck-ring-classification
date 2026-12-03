"""Exact field and affine cap equations for the coefficient certificate."""
import time
from pathlib import Path
from runpy import run_path
from contextlib import redirect_stdout
from io import StringIO
from functools import lru_cache
import sympy as sp
from sympy.polys.agca.extensions import MonogenicFiniteExtension
from sympy.polys.matrices import DomainMatrix
start=time.time();ROOT=Path(__file__).resolve().parent
with redirect_stdout(StringIO()):ns=run_path(str(ROOT/'r10_verify_near_root_balance.py'))
K=sp.QQ.cyclotomic_field(60);z=K.unit;q=z**12;xi=z**10;I=z**15
s5=q+q**-1-q**2-q**-2;phi=(1+s5)/2;invD=(9*s5-20)/5
roots=[z**i for i in range(60)]
@lru_cache(None)
def barK(a):
 out=K.zero
 for c in a.to_list():out=out/z+K(c)
 return out
kap=xi**4
X=(-s5*kap*(phi-1+kap)-1+q**-2)/(q**2-q**-2);Y=-1-X
E=MonogenicFiniteExtension(sp.Poly.from_list([K.one,-X,K.one],gens=sp.Symbol('u'),domain=K))
lift=lambda a:E.convert(a,K)
u=E.generator;v=(lift(Y)+lift((q-q**-1)*(kap**-1-kap))/(2*u-lift(X)))/2
uinv=1/u
@lru_cache(None)
def bar(a):
 if a in [E.zero,E.one]:return a
 out=E.zero
 for c in a.rep.to_list():out=out*uinv+lift(barK(c))
 return out
@lru_cache(None)
def fdir(e,odd):
 w=[K.zero]*5
 if odd:w[1]=I*q**-1;w[4]=-w[1]
 else:w[0]=K.one
 m=[[q**((i*j-2*i*i)%5)*xi**(-e)/s5 for j in range(5)]for i in range(5)]
 x=[sum((a*b for a,b in zip(row,w)),K.zero)for row in m]
 y=[sum((a*b for a,b in zip(row,x)),K.zero)for row in m]
 return [(a+b+c)/3 for a,b,c in zip(w,x,y)]
cols=[]
for e in [1,3,5]:
 for odd in ([False]if e==3 else[False,True]):
  f=fdir(e,odd)
  for orbit in ns['invariant_generators'](e):
   if any(r==t or s==uu or t==(uu^1)or(r==uu and s==t)for r,s,t,uu in orbit):
    cols.append({key:[roots[5*phase]*x for x in f]for key,phase in orbit.items()})
assert len(cols)==50
weights=[sum((a*barK(a)for val in col.values()for a in val),K.zero)for col in cols]
Rs=[]
for typ,(a,b)in enumerate([(u,v),(1/u,1/v),(v,1/u),(1/v,u)]):
 k=xi**4 if typ<2 else xi**2
 hs=[E.one,a,b,1/b,1/a]
 RR=[[-lift(k**-1/s5*q**((-2*j*j-r*j)%5))*hs[-r%5]for j in range(5)]for r in range(5)]
 Rs.extend([RR,RR])
@lru_cache(None)
def j2(k,g,r):return lift((-1)**r*(xi**(4 if r<4 else 2))**-1/s5*q**(-k*g%5))
@lru_cache(None)
def kb(k,j,r):return sum((j2(k,x,r)*bar(Rs[r][x][j])for x in range(5)),E.zero)
@lru_cache(None)
def capco(a,b,g,r):return lift(q**((g*(a+b)+2*b*b)%5))*kb((a+b)%5,g,r)
@lru_cache(None)
def trco(k,b,r,s):
 a=(k-b)%5
 return lift(q**(2*b*b%5))*sum((Rs[r][a][j]*bar(Rs[s][b][(j+b)%5])*lift(q**(a*(j+b)%5))for j in range(5)),E.zero)
zero=[K.zero]*5

def row(no):
 out=[]
 if no<128:
  s,rem=divmod(no,16);uu,which=divmod(rem,2)
  for col in cols:
   keys=[(i,s,i,uu)if which==0 else(s,i,uu,i)for i in range(8)]
   out.append(lift(sum((col.get(key,zero)[0]for key in keys),K.zero)))
  yy=lift(-invD)if s==uu else E.zero
 elif no<228:
  x=no-128;a,x=divmod(x,20);b,rr=divmod(x,4);r=2*rr;k=(a+b)%5
  for col in cols:
   out.append(sum((capco(a,b,g,uu)*lift(col[r,r^1,uu^1,uu][(g-b)%5])for g in range(5)for uu in range(8)if(r,r^1,uu^1,uu)in col),E.zero))
  yy=(Rs[r][a][-b%5]-lift(invD*q**(-2*k*k%5)))*lift(q**(2*b*b%5))
 else:
  k=no-228
  for col in cols:
   out.append(sum((trco(k,b,r,s)*lift(col[r,s,s,r][(k-2*b)%5])for b in range(5)for r in range(8)for s in range(8)if(r,s,s,r)in col),E.zero))
  rowloss=sum((bar(j2(k,i,r))*bar(Rs[r][j][i])*j2(k,j,r)for r in range(8)for i in range(5)for j in range(5)),E.zero)
  yy=8*sum((bar(Rs[r][j][j])for r in range(8)for j in range(5)),E.zero)-lift(40*invD*q**(-2*k*k%5))-lift(5*invD)*rowloss
 return out+[yy]
