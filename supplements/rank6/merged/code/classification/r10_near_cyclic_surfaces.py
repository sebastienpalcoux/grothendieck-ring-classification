from r10_near_surface_traces import *
from sympy import Matrix, mobius, totient
from collections import Counter
counts=Counter()
@cache
def charcoeff(v,d):
 # Coordinates in Q(zeta_d) with d|30.
 b=Matrix([roots[(30//d*k)%30][:8] for k in range(int(totient(d)))]).T
 y=Matrix([Q(a,v[-1]) for a in v[:8]])
 f=b.gauss_jordan_solve(y)[0]
 return tuple(Q(t) for t in f)
@cache
def ram(n,m):
 d=gcd(n,m);return int(mobius(n//d))*int(totient(n))//int(totient(n//d))
def check(N,h,labs):
 divs=[d for d in range(1,N+1) if not N%d]
 vals=[]
 for d in divs:
  m=N//d;e=gcd(m,30);t=trace(*powersig(N,h,labs,d))
  try:v=charcoeff(t,e)
  except ValueError:print('fail field',N,h,labs,d,t,flush=True);raise
  vals.append((m,e,v))
  # Galois compatibility for the other generators of the same cyclic subgroup.
  for k in range(2,m):
   if gcd(k,m)!=1:continue
   what=trace(*powersig(N,h,labs,d*k))
   want=plus(mul(mk([a.numerator],a.denominator),roots[(k*i*30//e)%30]) for i,a in enumerate(v))
   if want!=what:print('fail conjugacy',N,h,labs,d,k,what,want,flush=True);raise ValueError
 mm=[]
 for k in range(N):
  mult=sum(Q(a*ram(m,m//e*j-k),N) for m,e,f in vals for j,a in enumerate(f))
  if mult.denominator!=1 or mult<0:print('fail multiplicity',N,h,labs,k,mult,flush=True);raise ValueError
  mm.append(mult.numerator)
 return tuple(mm)
def signatures(G):
 for n in range(2,4*G+3):
  U=[i for i in range(1,n) if gcd(i,n)==1]
  for h in range(0,(G-1)//n+2):
   T=2*(G-1)-n*(2*h-2)
   def recur(j,q,ls):
    if ls or h:
     if sum(ls)%n==0 and (h or gcd(n,*ls)==1):
      g=1+(n*(2*h-2)+q)//2
      if 2<=g<=G and not (n*(2*h-2)+q)%2 and ls==min(tuple(sorted(a*k%n for a in ls)) for k in U):yield g,n,h,ls
    for k in range(j,n):
     w=n-gcd(k,n)
     if w<=T-q:yield from recur(k,q+w,ls+(k,))
   yield from recur(1,0,())
if __name__=='__main__':
 import sys
 for g,n,h,l in signatures(int(sys.argv[1]) if len(sys.argv)>1 else 6):
  c=check(n,h,l);counts[g]+=1
 print('cyclic covers passing by genus',dict(sorted(counts.items())))
