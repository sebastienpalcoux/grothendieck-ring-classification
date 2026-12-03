"""Exact quartic spectrum sieve at 303 < FPdim <= 600. Requires SymPy."""
from fractions import Fraction as F
from math import isqrt,prod
from functools import cache
from collections import defaultdict
from itertools import product
from sympy import factorint,Poly,Symbol

def square(n):return n>=0 and isqrt(n)**2==n
def contains(P,bound):
 m,b,c,d=P
 return min(4*bound-m,6*bound**2-3*m*bound+b,4*bound**3-3*m*bound**2+2*b*bound-c,
            bound**4-m*bound**3+b*bound**2-c*bound+d)>=0
def normalized():
 found=set()
 for A in range(5,733):
  primes=factorint(A)
  for ls in product(*(range(4*e+1) for e in primes.values())):
   C=prod(p**e for p,e in zip(primes,ls))
   if not 16*A<=C<=600*44**3:continue
   step=prod(p**((e+1)//2) for p,e in zip(primes,ls))
   lower=2*isqrt(C);upper=min(A*A//4,C//4+4,600*44+44*44)
   def add(B,R,L):
    xy=B-R
    uv=xy*xy-4*A*C+4*xy*R+16*C
    if xy<=0 or 4*xy>A*A or uv<=0 or A*A-2*xy-4*R<=0:return
    if not(square(uv) or square(uv*L)):return
    if not contains((A,B,C,C),600):return
    found.add((A,B,C))
   if C==A*A:
    for B in range(3*A,(A*A//4+2*A)//A*A+1,A):
     R=2*A;L=A*A-4*(B-R)
     if L<=0 or square(L):continue
     add(B,R,L)
   for R in range(((lower+step-1)//step)*step,upper+1,step):
    L=R*R-4*C
    if L<=0 or square(L):continue
    num=C*(A*R-C-A*A)
    if num<=0 or num%L:continue
    B=R+num//L
    if B*B%C:continue
    add(B,R,L)
 return found
@cache
def two_rat(mass):
 def go():
  for a in range(max(3,int(1/mass)+1),min(600,int(2/mass))+1):
   b=1/(mass-F(1,a))
   if b.denominator==1 and a<=b<=600:yield a,int(b)
 return tuple(go())
@cache
def two_quad(mass):
 # f+f'=M, ff'=M/mass, and (f+f')²/(ff')=M*mass in Z.
 a,b=mass.numerator,mass.denominator
 out=[]
 for M in range(b,1201,b):
  N=F(M)/mass
  if N.denominator!=1:continue
  N=int(N);dd=M*M-4*N
  if dd<=0 or square(dd) or M>1200 or 600**2-M*600+N<0:continue
  out.append((M,N))
 return tuple(out)
def scaled_spectra():
 ns=normalized();print('normalized',len(ns),flush=True)
 X=Symbol('x');g={}
 for A,B,C in ns:
  if not Poly(X**4-A*X**3+B*X**2-C*X+C,X).is_irreducible:continue
  ds=[]
  for M in range(A+1,min(733,2*A+1)):
   if (M*M*B)%(A*A) or (M**3*C)%(A**3) or (M**4*C)%(A**4):continue
   P=(M,M*M*B//(A*A),M**3*C//(A**3),M**4*C//(A**4))
   if not contains(P,600) or contains(P,303):continue
   # α=sD integral; D/Q divides D in the integral basis at any rational f.
   mass=1-F(A,M)
   rr=[ll for ll in two_rat(mass) if all(all(i%(f**(j+1))==0 for j,i in enumerate(P)) for f in ll)]
   qq=[ll for ll in two_quad(mass) if P[-1]%(ll[1]**2)==0]
   if rr or qq:ds.append((P,rr,qq))
  if ds:g[(A,B,C)]=ds
 print('normalized surviving',len(g),'scaled',sum(len(v) for v in g.values()),flush=True)
 return g
from itertools import combinations_with_replacement
T=1<<70
def val(q):
 q=F(q); n=q.numerator*T;d=q.denominator;return(n//d,-(-n//d))
def plus(a,b):return(a[0]+b[0],a[1]+b[1])
def neg(a):return(-a[1],-a[0])
def sub(a,b):return plus(a,neg(b))
def times(a,b):
 n=(a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]);return(min(n)//T,-(-max(n)//T))
def recip(a):assert a[0]>0;return(T*T//a[1],-(-T*T//a[0]))
def root_interval(P):
 x=Symbol('x');A,B,C=P
 poly=Poly(x**4-A*x**3+B*x*x-C*x+C,x)
 intervals=poly.intervals(eps=F(1,T))
 assert len(intervals)==4 and all(n==1 for _,n in intervals)
 return [ (int(q[0].p)*T//int(q[0].q),-(-int(q[1].p)*T//int(q[1].q))) for q,n in intervals]
V4=((1,0,3,2),(2,3,0,1),(3,2,1,0))
def perm_power(p,q):
 out=tuple(range(4))
 for _ in range(q):out=tuple(p[j] for j in out)
 return out
C4=tuple((p,perm_power(p,2),perm_power(p,3)) for p in ((1,2,3,0),(1,3,0,2),(2,3,1,0)))
groups=(V4,)+C4
def complement(M,N,j):
 # (1/H) (H/H'-1)^j + (1/H') (H'/H-1)^j
 # recurrence roots H/H'-1 and inverse minus one
 B=F(M*M-4*N,N)
 a=F(M,N);b=F(0)
 for i in range(j):a,b=b,B*b+B*a
 return a
def test(rows,P,extra,maxpow=3):
 p=[recip(q) for q in rows];G=groups
 out=[]
 for gi,g in enumerate(G):
  els=[[sub(times(rows[i],p[q[i]]),val(1)) for i in range(4)] for q in g]
  for flip in ([(False,)*3] if extra is None else ([(False,True,True),(True,False,True),(True,True,False)] if gi==0 else [(True,False,True)])):
   yes=True
   for depth in range(2,maxpow+1):
    for word in combinations_with_replacement(range(3),depth):
     ext=F(0)
     if extra and all(flip[j] for j in word):ext=complement(*extra,depth)
     low,hi=val(ext)
     for i in range(4):
      v=p[i]
      for j in word:v=times(v,els[j][i])
      low+=v[0];hi+=v[1]
     if hi<0 or -(-low//T)>hi//T:yes=False;break
    if not yes:break
   if yes:out.append((gi,flip))
 return out
def moment_sieve(g):
 out=[]
 for alpha,profiles in g.items():
  roots=root_interval(alpha)
  for P,rr,qq in profiles:
   rows=[times(r,val(F(P[0],alpha[0]))) for r in roots]
   if rr:
    gg=test(rows,P,None)
    if gg:out.append((alpha,P,rr,None,gg))
   for extra in qq:
    gg=test(rows,P,extra)
    if gg:out.append((alpha,P,None,extra,gg))
 print('after moments',len(out),flush=True)
 return out
@cache
def fundamental(x):
 n=prod(p for p,e in factorint(x).items() if e%2)
 return n if n%4==1 else 4*n
def integer(a):
 lo=-(-a[0]//T);hi=a[1]//T
 if lo==hi:return lo
 if lo>hi:return None
 raise ArithmeticError(a)
@cache
def partitions(alpha):
 rr=root_interval(alpha);out={}
 A0,B0,C0=alpha
 pair_data={}
 for p in V4:
  i=p[0];j,k=[s for s in range(4) if s not in (0,i)]
  blocks=(times(rr[0],rr[i]),times(rr[j],rr[k]))
  pair_data[p]=(i,j,k,plus(*blocks))
 # Separate all roots of the classical resolvent. This ensures that the exact
 # integer root tested below belongs to this chosen partition.
 by_size=sorted(data[-1] for data in pair_data.values())
 assert all(a[1]<b[0] for a,b in zip(by_size,by_size[1:]))
 for p,(i,j,k,enclosure) in pair_data.items():
  r=integer(enclosure)
  if r is None or r**3-B0*r*r+(A0*C0-4*C0)*r+4*B0*C0-A0*A0*C0-C0*C0!=0:continue
  A=sub(plus(rr[0],rr[i]),plus(rr[j],rr[k]))
  B=sub(times(rr[0],rr[i]),times(rr[j],rr[k]))
  x,y=integer(times(A,A)),integer(times(B,B))
  if x is None or y is None:continue
  xx=x or y
  if not xx or square(xx):continue
  disc=fundamental(xx)
  if x and y and fundamental(y)!=disc:continue
  out[p]=disc
 return out
def fourier(pp,g,i,gi):
 # character trivial at the indicated order-two element (i); equals -1 on other coset.
 z=g[i][0];j,k=[q for q in range(4) if q not in (0,z)]
 y=sub(plus(pp[0],pp[z]),plus(pp[j],pp[k]))
 return times(y,y)
def allowed_ratio(a,b):
 return (a%b==0 and square(a//b))
def field_sieve(data):
 out=[]
 for alpha,P,rr,qq,settings in data:
  ps=[recip(times(a,val(F(P[0],alpha[0])))) for a in roots_cache(alpha)]
  pr=partitions(alpha)
  for gi,flip in settings:
   g=groups[gi]
   dcs=[pr.get(h) for h in g]
   if gi==0:
    if not all(dcs) or len(set(dcs))!=3:continue
    disc=prod(dcs);chars=(0,1,2)
   else:
    if dcs[1] is None or len(pr)!=1:continue
    disc=0;chars=(1,)  # The cyclic case needs no field-discriminant computation.
   if disc and P[-1]%disc:continue
   if qq:
    M,N=qq;Delta=fundamental(M*M-4*N);f2=M*M-4*N
    jumps=F(f2,N*N)
    if dcs[flip.index(False)]!=Delta:continue
    if disc and not allowed_ratio(P[-1]*N,disc*Delta):continue
   else:jumps=0
   yes=True
   for i in chars:
    c=dcs[i];f2=fourier(ps,g,i,gi)
    if qq and not flip[i]:f2=plus(f2,val(2*jumps))
    if f2[0]*c>T:yes=False
   if not yes:continue
   if gi:
    cd=isqrt(disc//dcs[1]) if disc else max(15,dcs[1])
    y=sub(ps[0],ps[g[1][0]]);z=sub(ps[g[0][0]],ps[g[2][0]])
    if (times(y,y)[0]+times(z,z)[0])*cd>T:continue
   if rr:
    app=[]
    for l,m in rr:
     if not disc:app.append((l,m));continue
     if l!=m:
      if allowed_ratio(P[-1]*l*m,disc):app.append((l,m))
     else:
       # d=1 or signed fundamental quadratic discriminant whose absolute value divides 2f.
      if any(allowed_ratio(P[-1]*l*l,disc*d) for d in [1]+[j for j in range(3,2*l+1) if 2*l%j==0]):
       app.append((l,m))
    if not app:continue
   else:app=None
   out.append((alpha,P,app,qq,gi,flip,disc))
 print('after field constraints',len(out),'alpha',len({x[0] for x in out}),'scaled',len({x[1] for x in out}),flush=True)
 for row in out:print(row,flush=True)
 return out
roots_cache=cache(root_interval)

if __name__=='__main__':
 records=field_sieve(moment_sieve(scaled_spectra()))
 assert len(records)==6
 assert {(r[1],r[2] and tuple(r[2]),r[3],r[4],r[5]) for r in records} == {
  ((360,5850,30375,50625),((3,15),(5,5)),None,1,(False,False,False)),
  ((540,10440,64800,129600),None,(10,20),0,(True,True,False)),
  ((560,10400,64000,128000),None,(10,20),3,(True,False,True)),
  ((576,11520,73728,147456),((4,4),),None,0,(False,False,False)),
  ((384,9216,65536,131072),((4,4),),None,3,(False,False,False)),
  ((385,7975,45375,75625),((5,5),),None,3,(False,False,False))}
