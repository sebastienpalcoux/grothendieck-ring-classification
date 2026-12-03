"""Closed finite-order surface traces in the exact cyclotomic field of B18-02829."""
from pathlib import Path
from fractions import Fraction as Q
from functools import cache
from math import gcd,lcm
import itertools
s=Path('source/verify_near40.py')
if not s.exists():s=Path(__file__).resolve().parent.parent/'verify_near40.py'
sr=s.read_text();ns={'__file__':str(s)}
exec(sr.split('for i, j in product(range(RANK), repeat=2):')[0],ns)
S0=ns['S'];tw=ns['twist'];den=ns['DEN']
phi=(1,1,0,-1,-1,-1,0,1,1)
def red(v):
 v=list(v)+[0]*max(0,8-len(v))
 for i in range(len(v)-1,7,-1):
  if v[i]:
   x=v[i]
   for j,c in enumerate(phi):v[i-8+j]-=c*x
 return tuple(v[:8])
# Ring elements use a single denominator.
Z=(0,)*8+(1,);O=(1,)+(0,)*7+(1,)
def mk(v,d=1):
 v=red(v);g=gcd(d,*v)*(-1 if d<0 else 1)
 return tuple(x//g for x in v)+(d//g,)
@cache
def add(a,b):
 if a==Z:return b
 if b==Z:return a
 d=lcm(a[-1],b[-1]);x=d//a[-1];y=d//b[-1]
 return mk(tuple(u*x+v*y for u,v in zip(a[:-1],b[:-1])),d)
@cache
def mul(a,b):
 if a==Z or b==Z:return Z
 if a==O:return b
 if b==O:return a
 v=[0]*15
 for i,x in enumerate(a[:8]):
  for j,y in enumerate(b[:8]):v[i+j]+=x*y
 return mk(v,a[-1]*b[-1])
roots=[mk([0]*n+[1]) for n in range(30)]
def gauss(v,k):return roots[(v*k)%30]
def sq5(a,b,d):return mk(red([a]+[0]*5+[b]+[0]*5+[-b]+[0]*5+[-b]+[0]*5+[b]),d)
S=[[sq5(a,b,den) for a,b in row] for row in S0]
Sfirst=S[0]
Sinv=[sq5(den*a,-den*b,a*a-5*b*b) for a,b in S0[0]]
@cache
def power(v,n):
 if not n:return O
 a=power(v,n//2);b=mul(a,a);return mul(b,v) if n%2 else b
def plus(v):
 w=Z
 for q in v:w=add(w,q)
 return w
@cache
def modular(k,n):
 """First column of a modular transformation with primitive first column (k,n)."""
 if n==0:return (O,)+(Z,)*17
 if n<0:return modular(-k,-n) # all labels are self-dual
 q,r=divmod(k,n);v=modular(n,-r)
 return tuple(mul(roots[(q*t)%30],plus(mul(a,b) for a,b in zip(row,v))) for t,row in zip(tw,S))
@cache
def trace(h,slopes):
 # All slopes are reduced Seifert meridians, with integral sum.
 m=sum(slopes);assert m.denominator==1
 ts=[modular(q.numerator,q.denominator) for q in slopes]
 coeff=[O]*18
 for t in ts:coeff=[mul(x,y) for x,y in zip(coeff,t)]
 po=2-2*h-len(ts)
 return plus(mul(mul(x,power(so,abs(po))),roots[(-int(m)*w)%30]) for x,so,w in zip(coeff,Sfirst if po>=0 else Sinv,tw))
def powersig(N,h,labels,a):
 d=gcd(N,a);n=N//d;g=1+Q(N,2)*(2*h-2+sum(1-Q(gcd(N,j),N) for j in labels))
 sig=[]
 if n>1:
  for j in labels:
   k=gcd(j,d);v=(pow(a//d,-1,n)*(j//k))%n
   if v:sig += [Q(v,n)]*k
 h2=1+Q(g-1,n)-sum((1-Q(1,t.denominator))/2 for t in sig)
 assert h2.denominator==1
 return int(h2),tuple(sorted(sig))
def torus_test():
 specs=[[(1,4),(1,4),(1,2)],[(1,2)]*4,[(1,3)]*3,[(1,2),(1,3),(1,6)]]
 for sp in specs:
  t=trace(0,tuple(Q(x,y) for x,y in sp));print(sp,t)
def klein():
 traits=[trace(3,()),trace(1,(Q(1,2),)*4),trace(1,(Q(1,3),Q(2,3))),trace(1,(Q(1,2),)*2),trace(0,(Q(1,7),Q(2,7),Q(4,7))),trace(0,(Q(3,7),Q(5,7),Q(6,7)))]
 print('Klein trace',traits)
 assert all(v[1:]==(0,)*7+(1,) for v in traits)
 t=[v[0] for v in traits]; assert t[-1]==t[-2]
 # Classes 1,2,3,4,7A,7B, with conjugate equal traces.
 rows=[[1,1,1,1,2],[3,-1,0,1,-1],[3,-1,0,1,-1],[6,2,0,0,-2],[7,-1,1,-1,0],[8,0,-1,0,2]]
 m=[Q(sum(n*a*b for n,a,b in zip([1,21,56,42,24],t,row)),168) for row in rows]
 print('Klein m',m)
 assert all(a.denominator==1 and a>=0 for a in m)
if __name__=='__main__':torus_test();klein()
