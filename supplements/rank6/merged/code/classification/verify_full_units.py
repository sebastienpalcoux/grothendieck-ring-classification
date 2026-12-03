"""Certify the full unit bases in the quartic and sextic height sweep."""
from fractions import Fraction as F
from math import ceil,floor,isqrt,prod
from sympy import Matrix,Poly,symbols,resultant
try:
 from r10_unit_tube import DATA,Q,arithmetic,interval_polynomial,logbound
except ImportError:
 from verify_unit_tube import DATA,Q,arithmetic,interval_polynomial,logbound

def integer_ball(G,bound):
 """Enumerate the integral vectors a with a^t G a <= bound, by exact LDL."""
 L,D=G.LDLdecomposition(hermitian=False);r=G.rows;a=[0]*r
 diagonal=[F(x) for x in D.diagonal()];l=[[F(L[i,j]) for j in range(r)] for i in range(r)]
 def visit(i,rem):
  if i<0:yield tuple(a);return
  center=-sum(l[j][i]*a[j] for j in range(i+1,r));rad=rem/diagonal[i]
  margin=isqrt(rad.numerator//rad.denominator)+1
  for x in range(ceil(center-margin),floor(center+margin)+1):
   cost=diagonal[i]*(x-center)**2
   if cost<=rem:
    a[i]=x;yield from visit(i-1,rem-cost)
 yield from visit(r-1,F(bound))

def verify(r):
 c,_,aa,_=DATA[r];d=r-1; X=symbols('x');P=Poly(sum(a*X**i for i,a in enumerate(c)),X)
 assert P.is_irreducible
 if r==6:
  t=symbols('t');assert Poly(resultant(t**3+t**2-2*t-1,X*X+X*t-t*t,t),X)==P
 assert P.discriminant()=={4:1125,6:300125}[r]
 roots=[tuple(F(x) for x in I) for I,m in P.intervals(eps=F(1,10**27))]
 assert len(roots)==r
 one,pad,mul,ev,invunit,power=arithmetic(c);B=[tuple(int(i==j) for j in range(r)) for i in range(r)]
 def tr(x):return sum(mul(x,b)[i] for i,b in enumerate(B))
 gram=Matrix([[tr(mul(a,b)) for a in B] for b in B]);M=10**12
 emb=[[(floor(M*L),ceil(M*H)) for i in range(r) for L,H in [interval_polynomial(B[i],I)]] for I in roots]
 def interval(v,row):
  l=h=0
  for x,(a,b) in zip(v,row):
   w,z=x*a,x*b;l+=min(w,z);h+=max(w,z)
  return l,h
 def absinterval(l,h):return ((0 if l<=0<=h else min(abs(l),abs(h))),max(abs(l),abs(h)))
 logrows=[];haus=[]
 for row in emb:
  logs=[];radius=F(1)
  for u in aa:
   a,b=absinterval(*interval(u,row));assert a>0
   radius*=max(F(b,M),F(M,a))
   l,h=logbound(F(a,M))[0],logbound(F(b,M))[1];assert h-l<=2
   logs.append((l+h)//2)
  logrows.append(logs);haus.append(radius)
 # Orthogonal trace bounds for unknown representatives of the quotient.
 bound=ceil(sum(haus));assert bound=={4:24,6:154}[r]
 A=Matrix(logrows[:d])/Q;J=A.inv();norm=max(sum(abs(x) for x in J.row(i)) for i in range(d))
 # For a true centered coordinate vector a_j with |a_j|<=1/2,
 # every tabulated log differs from its midpoint by <=2/Q, hence
 # ||J log|x| - a||_inf <= ||J||_inf*d/Q, in natural-log units.
 slack=norm*d/Q;JJ=[[F(J[i,j]) for j in range(d)] for i in range(d)]
 # The integer embedding bounds avoid explicit norms in the preliminary sieve.
 checked=near=0;inside=[]
 for v in integer_ball(gram,bound):
  checked+=1
  en=[absinterval(*interval(v,row)) for row in emb]
  if prod(l for l,h in en)>M**r or prod(h for l,h in en)<M**r:continue
  if any(h*h*frac.numerator<M*M*frac.denominator or l*l*frac.denominator>M*M*frac.numerator for (l,h),frac in zip(en,haus)):continue
  near+=1
  ll=[(F(logbound(F(a,M))[0],Q),F(logbound(F(b,M))[1],Q)) for a,b in en[:d]]
  def misses(row):
   ls=hs=F(0)
   for z,(a,b) in zip(row,ll):ls+=min(z*a,z*b);hs+=max(z*a,z*b)
   return ls>F(1,2)+slack or hs< -F(1,2)-slack
  if not any(misses(row) for row in JJ):inside.append(v)
 assert set(inside)=={one,tuple(-x for x in one)}
 for u in aa:invunit(pad(u))
 print(f'rank {r}: {checked} trace-ball vectors, {near} possible unit representatives, only +1 and -1 in the centered cell',flush=True)
if __name__=='__main__':
 for r in (4,6):verify(r)
