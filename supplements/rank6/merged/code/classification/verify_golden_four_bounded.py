"""Golden profiles (4,b) with 5<b<5000. Exact field, character and tensor filters."""
from collections import Counter
from fractions import Fraction as F
from functools import cache, lru_cache,reduce
from itertools import combinations
from math import gcd,lcm,isqrt
import sympy as sp
from sympy import factorint
from verify_golden_remaining import (aff,base,conj,det,dot,g_rows,groups,move,mul,
    perms,plus,power,scale,sign5,sigs,sqrtq)

def spec4(b):
 a=4;s=1-F(1,a)-F(1,b)
 upper=2/(s-F(633,1000)-F(2,3500));Jcap=upper.numerator//upper.denominator+1
 for L in range(5,2*Jcap+1,5):
  for y in range(1,L//2+1):
   if (L-y)%2 or 5*y*y>(2*Jcap-L)**2:continue
   N=(L*L-5*y*y)//4
   if N<=L or L*L%N:continue
   h=s-F(L,N)
   if h<=0 or max(F(),h-F(2,3500))**2+F(5*y*y,N*N)>F(1,5):continue
   yield (L,y,N),h
@lru_cache(None)
def local(M,M1,M2,J):
 uf=(1,0);n=0;valid=[]
 while True:
  uf=((uf[0]+uf[1])%M,(uf[0]+2*uf[1])%M);n+=1;c=(uf[0]+1,uf[1])
  if all(z%M1==0 for z in c) and all(z%M2==0 for z in mul(c,conj(J))):valid.append(n)
  if uf==(1,0):break
 if not valid:return None
 step=n//len(valid);res=valid[0]%step;assert all(x%step==res for x in valid);return step,res
def test4(b,p,h):
 L,y,N=p;J=((L-y)//2,y);P,Q=h.as_integer_ratio();ell=lcm(4,b)
 M1=P*ell//gcd(Q,ell);M2=P*N//gcd(Q,N);M=lcm(M1,M2)
 req=[]
 for prime,e in factorint(M).items():
  m=prime**e;c=local(m,gcd(m,M1),gcd(m,M2),tuple(t%m for t in J))
  if c is None:return None
  if any((c[1]-r)%gcd(c[0],T) for T,r in req):return None
  req.append(c)
 return req
def ar():
 out=[]
 for b in sorted({z*z*w for z in range(1,71) for w in (1,5) if 5<z*z*w<5000}):
  for p,h in spec4(b):
   req=test4(b,p,h)
   if req is not None:out.append((b,p,h,req))
 print('ar',len(out),Counter(p[:2] for b,p,h,req in out),flush=True);return out
@cache
def fixed(J):
 L,y,N=J;out=[]
 for chi in g_rows(L,y):
  A,B=zip(*chi);sts=[pp for pp in perms if all(chi[i]==chi[pp[i]] for i in range(6))]
  seen=set()
  for G in groups(4,1):
   r=G[1]
   if dot(r,A) or dot(r,B):continue
   g=min(move(G,p) for p in sts)
   if g in seen:continue
   seen.add(g);r=g[1]
   M=sp.Matrix([A,B,r]);ids=next((z for z in combinations(range(1,6),3) if M[:,list(z)].det()),None)
   if not ids:continue
   left=[v for v in range(1,6) if v not in ids]
   coeff=-M[:,list(ids)].inv()*M[:,[0]+left]
   den=int(sp.ilcm(*(x.q for x in coeff)));coeff=den*coeff
   R=[[den,0,0],None,None,None,None,None]
   for i,t in enumerate(ids):R[t]=list(map(int,coeff.row(i)))
   for i,t in enumerate(left):R[t]=[0,den*(i==0),den*(i==1)]
   C,Y,Z=map(tuple,zip(*R));hats=tuple(p for p in sts if tuple(r[i] for i in p)==r)
   out.append((chi,g,C,Y,Z,den,hats))
 return out
def conic(C,Y,Z,d,b):
 B=dot(Z,Z);G,E,F=dot(Y,Y),dot(Y,Z),dot(C,Y);K=dot(C,Z);L=dot(C,C)-b*d*d
 for t in range(-isqrt(b-1),isqrt(b-1)+1):
  j=E*t+K;cum=G*t*t+2*F*t+L;v=j*j-B*cum
  if v<0:continue
  w=isqrt(v)
  if w*w!=v:continue
  for ps in {w,-w}:
   z,r=divmod(-j+ps,B)
   if r:continue
   vals=[c+t*x+z*y for c,x,y in zip(C,Y,Z)]
   if all(v%d==0 for v in vals):yield tuple(v//d for v in vals)
def frames(bb,p,h):
 L,y,N=p;J=((L-y)//2,y);Ji=scale(conj(J),F(1,N))
 for chi,G,C,Y,Z,den,hats in fixed(p):
  A,B=zip(*chi); r=G[1];parts=[mul(w,Ji) for w in chi];seen=set()
  for Hs in conic(C,Y,Z,den,bb):
   Hs=min(tuple(Hs[i] for i in pp) for pp in hats)
   if Hs in seen:continue
   seen.add(Hs); rr=[q[1:] for q in (r,Hs,A,B)];v=[0]+[(-1)**i*det([row[:i]+row[i+1:] for row in rr]) for i in range(5)]
   gg=reduce(gcd,v)
   if not gg:continue
   if max(v)<=0:v=[-z for z in v]
   if min(v)<0:continue
   v=tuple(z//gg for z in v);Q=dot(v,v);anchor=tuple((F(i==0)-F(r[i],4)-F(Hs[i],bb)-2*c-d)/h for i,(c,d) in enumerate(parts))
   if any(not vi and (hi<1 or hi.denominator>1 or hi==1 and (abs(c)!=1 or d or abs(r[i])!=1 or abs(Hs[i])!=1)) for i,(vi,hi,(c,d)) in enumerate(zip(v,anchor,chi))):continue
   root=sqrtq(1/(h*Q));w=sqrtq(1/(5*h*Q))
   if root is None and w is None:continue
   t0=(root,0) if root is not None else scale((-1,2),w)
   yield G,(0,Hs,()),v,Q,chi,parts,anchor,t0,tuple(range(6))
def bscan(all_profiles):
 ct=Counter();out=[]
 for b,p,h,req in all_profiles:
  for X in frames(b,p,h):
   out.append(((4,b),p,h,X));ct[b,p[:2]]+=1
 print('Character frames:',len(out));return out
def low(allrows):
 out=[];ct=Counter()
 for ab,p,h,X in allrows:
  a,b=ab;L,y,N=p;G,H,v,Q,chi,parts,A,t0,dual=X;J=((L-y)//2,y);Ji=scale(conj(J),F(1,N))
  for n in range(1,20):
   D=scale(plus((1,0),power((1,1),n)),1/h)
   if sign5(plus(D,(-3500,0)))<=0 or sign5(plus(D,(-10**8,0)))>=0:continue
   if any(z.denominator>1 or z%a or z%b for z in D) or any(z.denominator>1 for z in mul(D,Ji)):continue
   DN=mul(D,conj(D))[0];Di=scale(conj(D),1/DN);t=mul(t0,power((0,1),n));d=[plus((u,0),scale(t,vi)) for u,vi in zip(A,v)]
   if mul(t,conj(t))!=(-1/(h*Q),0):continue
   if any(c.denominator>1 or z.denominator>1 or z<0 or 2*c+z<0 or sign5(plus((c,z),(-1,0)))<0 for c,z in d):continue
   if 5*(F(D[1],DN)**2+F(y,N)**2)>F(1,5):continue
   ct['exact']+=1;ss=list(sigs(ab,p,h,X,(D,t,Di,DN)))
   if not ss:continue
   ct['signed']+=1;c=base(ab,p,h,X);k=(2*t[0]+t[1])/Q
   c={ix:q+k*v[ix[0]]*v[ix[1]]*v[ix[2]] for ix,q in c.items()}
   if any(z.denominator>1 or z<0 for z in c.values()):continue
   if not any(all(sm!=-1 or all(c[i,dual[i],m]%2==0 for i in range(6)) for m,sm in enumerate(si)) for si in ss):continue
   ct['based']+=1
   if DN%3 and any(F(i==0)+h*(2*t[0]+t[1])*v[i]+F(5*y,N)*chi[i][1]>c[i,i,i] for i in range(6)):continue
   out.append((ab,p,n,D,X,ss))
 assert ct=={'exact':20,'signed':3} and not out
 print('Finite-height checks:',ct,'survivors:',len(out));return out


def run():
    profiles=ar()
    assert len(profiles)==48
    rows=bscan(profiles)
    assert len(rows)==260
    low(rows)
    out=[]
    signed=0
    for ab,p,h,X in rows:
        signatures=list(sigs(ab,p,h,X))
        signed+=bool(signatures)
        if signatures and aff(ab,p,h,X,signatures) is not None:
            out.append((ab,p,h,X,signatures))
    print("Signed frames:",signed,"affine:",len(out),Counter(ab[1] for ab,p,h,X,signatures in out),flush=True)
    assert signed==51 and len(out)==33
    assert all(p==(15,3,45) for ab,p,h,X,signatures in out)
    assert {ab[1] for ab,p,h,X,signatures in out}=={16,100,256,676,784,1024,1444,1600,1936,3136,4624,4900}
    print('High affine directions:',Counter(ab[1] for ab,p,h,X,signatures in out))
    return out
if __name__=='__main__':
    run()

def sixteen_modular_certificate():
    f=(1,0)
    valid=[]
    for n in range(612):
        if (4*(2*f[0]+f[1])-593)%289==0:
            valid.append(n)
        f=(f[1],sum(f)%289)
    assert f==(1,0) and valid==list(range(9,612,36))
    f=power((0,1),5);A=(17,1,-15,3,6,-16);v=(0,1,2,3,6,1)
    chi=((1,0),(-1,1),(0,-1),(0,0),(0,0),(1,1))
    da=[(hi+4*f[0]*vi)*pow(17,-1,3)%3 for hi,vi in zip(A,v)]
    assert [r for r in (-1,0,1) if all((d+2*a+(1+r)*b)%3==0 for d,(a,b) in zip(da,chi))]==[-1]
if __name__=='__main__':
    sixteen_modular_certificate()
