"""Exact finite enumeration of the golden common-four sector above the 3500 window."""
from collections import Counter
from fractions import Fraction as F
from functools import reduce
from itertools import combinations_with_replacement,product
from math import gcd
from verify_golden_common_heights import dot,rows,mul,conj
from verify_golden_common import power,plus,scale
from math import isqrt
u=(1,1); one=(1,0)
powers=[power(u,n) for n in range(20)]
def sign5(z):
 a,b=z; r=2*a+b
 if min(r,b)>=0:return int(bool(r or b))
 if max(r,b)<=0:return -int(bool(r or b))
 return ((r>0)-(r<0))*((r*r>5*b*b)-(r*r<5*b*b))
def fdims(Jcap=8192,Dbound=10**8):
 for L in range(5,2*Jcap+1,5):
  for y in range(1,min(isqrt((L*L-1)//5),isqrt((2*Jcap-L)**2//5))+1):
   if (L-y)%2:continue
   N=(L*L-5*y*y)//4
   if N<=2*L or L*L%N:continue
   h=F(1,2)-F(L,N); J=((L-y)//2,y)
   for n,U in enumerate(powers):
    if not n:continue
    dA,dB=plus(one,U)
    dA,dB=F(dA)/h,F(dB)/h
    if dA.denominator!=1 or dB.denominator!=1:continue
    p,q=D=(int(dA),int(dB))
    if q%4 or p%4 or (2*p+q)%5:continue
    if sign5(plus(D,scale(J,-1)))<=0:continue
    if sign5(plus(D,(-3500,0)))<=0:continue
    if sign5(plus(D,(-Dbound,0)))>=0:break
    if any(z%N for z in mul(D,conj(J))):continue
    DN=mul(D,conj(D))[0]
    if 5*(F(q,DN)**2+F(y,N)**2)>F(1,5):continue
    yield (L,y,N),D,n,h
def sqrtq(x):
 a,b=isqrt(x.numerator),isqrt(x.denominator)
 if a*a==x.numerator and b*b==x.denominator:return F(a,b)
def checkfinite():
 counts=Counter();surv=Counter()
 for (L,y,N),D,n,h in fdims():
  counts['profiles']+=1
  J=((L-y)//2,y);Ji=scale(conj(J),F(1,N));j=F(L,N);DN=mul(D,conj(D))[0]; Di=scale(conj(D),F(1,DN))
  g=1-5*(F(D[1],DN)**2+F(y,N)**2)
  for chi in rows(J):
   A,B=zip(*chi);AA=(2*A[2],A[4],A[5]);BB=(2*B[2],B[4],B[5])
   v3=[AA[(i+1)%3]*BB[(i+2)%3]-AA[(i+2)%3]*BB[(i+1)%3] for i in range(3)];gg=reduce(gcd,v3)
   if not gg:continue
   if max(v3)<=0:v3=[-z for z in v3]
   if min(v3)<0:continue
   v=(0,0,v3[0]//gg,v3[0]//gg,v3[1]//gg,v3[2]//gg);Q=dot(v,v)
   offsets=[mul(c,Ji) for c in chi];H=[(F(i<2,2)-2*a-b)/h for i,(a,b) in enumerate(offsets)]
   t0=power((0,1),n);r=sqrtq(1/(Q*h));w=sqrtq(1/(5*Q*h))
   if r is not None:t=scale(t0,r)
   elif w is not None:t=scale(mul(t0,(-1,2)),w)
   else:continue
   if mul(t,conj(t))!=(-1/(h*Q),0):continue
   d=[plus((hh,0),scale(t,vv)) for hh,vv in zip(H,v)]; 
   if any(a.denominator>1 or b.denominator>1 or sign5(plus((a,b),(-1,0)))<0 or b<0 or 2*a+b<0 for a,b in d):continue
   counts['positive pairs']+=1
   dp=[mul(w,Di) for w in d];Vd=[p[1] for p in dp];Vj=[p[1] for p in offsets]
   for gaussian in (False,True):
    e=(1,0,0,0,0,0);ss=[]
    for tail in product((-1,1),repeat=2 if gaussian else 4):
     sig=(1,1,0,0)+tail if gaussian else (1,1)+tail
     def good(s,k):
      t1=dot(Vd,s);t2=dot(Vj,s)
      return t1*t1<=k*k*g*g and t1*t1+t2*t2+5*(F(D[1],DN)*t1+F(y,N)*t2)**2/g<=k*k*g
     if good(e,F(1,4)) and good(sig,F(1,4)) and all(good(tuple(a+z*b for a,b in zip(e,sig)),F(1,2)) for z in(-1,1)):ss.append(sig)
    if not ss:continue
    counts['indicator']+=1
    A=(1,-1,0,0,0,0);T=(0,0,1,-1,0,0)
    def C(i,k,l):
     val=F(A[i]*A[k]*A[l]+(1-2*gaussian)*(A[i]*T[k]*T[l]+A[k]*T[i]*T[l]+A[l]*T[i]*T[k]),2)
     for R,P in ((d,Di),(chi,Ji)):
      a,b=mul(P,mul(R[i],mul(R[k],R[l])));val+=2*a+b
     return val
    cc=[C(*idx) for idx in combinations_with_replacement(range(6),3)]
    if min(cc)<0 or any(z.denominator>1 for z in cc):continue
    trind=DN%3
    if trind:
     ind=[sum(2*a+b for a,b in (mul(zz[i],conj(ww)) for zz,ww in ((d,Di),(chi,Ji))))+F(A[i],2) for i in range(6)]
     if any(ind[i]>C(i,i,i) or -2*ind[i]>C(i,i,i) for i in range(6)):continue
    counts['pre-parity']+=1
    def dual(i):return 5-i if gaussian and i in (2,3) else i
    possible=[sig for sig in ss if all(C(i,dual(i),m)%2==0 for m in range(6) if sig[m]<0 for i in range(6))]
    if possible:surv[L,y,n]+=1

 assert counts=={'profiles':47,'positive pairs':354,'indicator':122,'pre-parity':16}
 assert not surv
 print(dict(counts),'parity survivors',dict(surv))
if __name__=='__main__':checkfinite()
