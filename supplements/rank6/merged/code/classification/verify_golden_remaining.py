"""Exact exclusion of the remaining unequal five-profiles and equal six/eight profiles."""
from math import lcm
from verify_golden_common import plus,power
from verify_golden_common_finite import sign5
from verify_golden_common_heights import dot
from verify_quadratic_lowmass import groups,sphere,perms,move,det,bezout
from verify_golden_common import mul,conj,scale
from verify_golden_common_finite import sqrtq
from fractions import Fraction as F
from functools import lru_cache,reduce
from collections import Counter
from itertools import product
from math import gcd
@lru_cache(None)
def g_rows(L,y):
 N=(L*L-5*y*y)//4; bb=L//5; aa=(L-y)//2-bb; ab=(y-bb)//2
 if (y-bb)%2:return []
 ans=set()
 for a in sphere(aa-1,5):
  for b in sphere(bb,5):
   if dot(a,b)!=ab:continue
   ans.add(tuple(sorted(zip(a,b))))
 return [tuple(((1,0),)+x) for x in sorted(ans)]
def fe(a,b,L,y,N):
 J=((L-y)//2,y);j=F(L,N);Ji=scale(conj(J),F(1,N));h=1-F(1,a)-F(1,b)-j
 for chi in g_rows(L,y):
  A,B=zip(*chi);p=[mul(z,Ji) for z in chi]
  sts=[q for q in perms if all(chi[i]==chi[q[i]] for i in range(6))]
  seen=set()
  def repel(group):
   d,r,t=group
   return dot(A,r) or dot(B,r) or t and (dot(A,t) or dot(B,t))
  fr=groups(a,2 if a==b else 1)
  second=[g for g in groups(b,1) if not repel(g)] if a!=b else []
  for G in fr:
   if repel(G):continue
   G0=min(move(G,pp) for pp in sts)
   if G!=G0:continue
   pairset=[(G,None)] if a==b else [(G,H) for H in second if not dot(G[1],H[1])]
   for G,H in pairset:
    if H is not None:
     key=min((move(G,pp),move(H,pp)) for pp in sts)
     if key in seen:continue
     seen.add(key);G,H=key
    sh=(G[1],G[2] if H is None else H[1]);rr=[q[1:] for q in (*sh,A,B)]
    v=[0]+[(-1)**i*det([row[:i]+row[i+1:] for row in rr]) for i in range(5)]
    gg=reduce(gcd,v)
    if not gg:continue
    if max(v)<=0:v=[-k for k in v]
    if min(v)<0:continue
    v=tuple(k//gg for k in v);Q=dot(v,v)
    anchor=tuple((F(i==0)-F(G[1][i],a)-(F(H[1][i],b) if H else 0)-2*c-d)/h for i,(c,d) in enumerate(p))
    if any(not vi and (hi<1 or hi.denominator>1 or hi==1 and (abs(c)!=1 or d)) for vi,hi,(c,d) in zip(v,anchor,chi)):continue
    root=sqrtq(1/(h*Q));w=sqrtq(1/(5*h*Q))
    if root is None and w is None:continue
    r0=(root,0) if root is not None else scale((-1,2),w)
    dual=None
    if G[0]>=0: dual=tuple(range(6))
    else:
     dual=next((pp for pp in sts if all(pp[pp[i]]==i and G[1][pp[i]]==G[1][i] and G[2][pp[i]]==-G[2][i] and v[pp[i]]==v[i] and anchor[pp[i]]==anchor[i] for i in range(6))),None)
     if dual is None:continue
    yield (G,H,v,Q,chi,p,anchor,r0,dual)
def candidates(a,b,boundD=3500):
 s=1-F(1,a)-F(1,b)
 for L in range(5,121,5):
  for y in range(1,L//2+1):
   if (L-y)%2:continue
   N=(L*L-5*y*y)//4
   if N<=L or L*L%N:continue
   j=F(L,N);h=s-j
   if h<=0 or max(F(),h-F(2,boundD))**2+F(5*y*y,N*N)>F(1,5):continue
   yield (L,y,N),h
def hist(a,b,p,h):
 L,y,N=p;J=((L-y)//2,y);P,Q=h.as_integer_ratio();M=P*lcm(a,b,N);U=(1,0);n=0;ok=[]
 while True:
  U=tuple(t%M for t in mul(U,(1,1)));n+=1
  D=scale(plus((1,0),U),Q)
  if all(z%(P*lcm(a,b))==0 for z in D) and all(z%(P*N)==0 for z in mul(D,conj(J))):ok.append(n)
  if U==(1,0):return n,ok
 if n>10000000:raise ValueError

def scan():
 out=[]
 for a,b in [(5,b) for b in [9,16,20,25,36,45,49]]+[(6,6),(8,8),(8,10)]:
  cc=Counter()
  for p,h in candidates(a,b):
   m,n=hist(a,b,p,h)
   if not n:continue
   for X in fe(a,b,*p):
    out.append(((a,b),p,h,X));cc[p[:2]]+=1
  print(a,b,cc,flush=True)
 return out
def short(ab,X,i,k,l):
 a,b=ab;G,H,*_=X
 if H is not None:
  return F(G[1][i]*G[1][k]*G[1][l],a)+F(H[1][i]*H[1][k]*H[1][l],b)
 di,A,B=G
 return F(A[i]*A[k]*A[l]+di*(A[i]*B[k]*B[l]+A[k]*B[i]*B[l]+A[l]*B[i]*B[k]),4*a)
def sigs(ab,p,h,X,D=None):
 L,y,N=p;a,b=ab;G,H,v,Q,chi,parts,A,t0,dual=X;e=(1,0,0,0,0,0);A0,B0=zip(*chi)
 if D:
  glob,t,Di,DN=D;real=[plus((hi,0),scale(t,vi)) for hi,vi in zip(A,v)]
  vd=[mul(c,Di)[1] for c in real];wd=F(glob[1],DN)
 hiD=F(10**8);ep=2/hiD
 vj=[q[1] for q in parts];wj=F(y,N);J=((L-y)//2,y)
 if N%2:target=mul(J,scale(J,F(1,N)))
 for nu in product(*(((-1,1) if z==i else (0,)) if i else (1,) for i,z in enumerate(dual))):
  if N%2 and (dot(nu,A0),dot(nu,B0))!=target:continue
  if a%2 and H is not None and dot(nu,G[1])!=1:continue
  if b%2 and H is not None and dot(nu,H[1])!=1:continue
  if all(i==s for i,s in enumerate(dual)) and any(n<0 and (a%2 and H and G[1][i]%2 or b%2 and H and H[1][i]%2 or N%2 and (A0[i]%2 or B0[i]%2)) for i,n in enumerate(nu)):continue
  def permits(ss,k,slack,norm):
   V=dot(ss,vj)
   if D:
    U=dot(vd,ss);g=1-5*slack*(wd*wd+wj*wj)
    return U*U<=k*k*g*g and U*U+V*V+5*slack*(wd*U+wj*V)**2/g<=k*k*g
   U=-h*dot(ss,A);err=F(2*norm,10000);g=1-slack*(max(F(),h-ep)**2+5*wj*wj)
   if g<=0:return False
   u=max(F(),abs(U)-err)
   if u*u>5*k*k*g*g:return False
   c=max(F(),abs(h*U+5*wj*V)-h*err-ep*(abs(U)+err))
   return u*u/5+V*V+slack*c*c/(5*g)<=k*k*g
  if all(permits(ss,k,l,m) for ss,k,l,m in [(e,F(1,4),1,1),(nu,F(1,4),1,3),(tuple(x+y for x,y in zip(e,nu)),F(1,2),1,3),(tuple(x-y for x,y in zip(e,nu)),F(1,2),1,3),(tuple(x+4*y for x,y in zip(e,nu)),F(1),2,11)]):yield nu
def base(ab,p,h,X):
 a,b=ab;L,y,N=p;G,H,v,Q,chi,parts,A,t0,dual=X;J=((L-y)//2,y);Ji=scale(conj(J),F(1,N))
 out={}
 for i,k,l in product(range(6),repeat=3):
  c,d=mul(Ji,mul(chi[i],mul(chi[k],chi[l])))
  out[i,k,l]=2*c+d+short(ab,X,i,k,l)+h*A[i]*A[k]*A[l]+(A[i]*v[k]*v[l]+A[k]*v[i]*v[l]+A[l]*v[i]*v[k])/Q
 return out
def aff(ab,p,h,X,sig):
 a,b=ab;L,y,N=p;G,H,v,Q,chi,parts,A,t0,dual=X
 c=base(ab,p,h,X);z=bezout(v)
 r=-sum(z[i]*z[k]*z[l]*q for (i,k,l),q in c.items())%1
 c={ix:q+r*v[ix[0]]*v[ix[1]]*v[ix[2]] for ix,q in c.items()}
 if any(q.denominator>1 or (not v[i]*v[k]*v[l] and q<0) for (i,k,l),q in c.items()):return None
 d,e=(h*Q).as_integer_ratio()
 shifts=[F(5*y,N)*t[1] for t in chi]
 if any(not vi and s+int(i==0)<0 for i,(vi,s) in enumerate(zip(v,shifts))):return None
 for k in range(2*e):
  if any((d*(r+k)*vi/e+s).denominator!=1 for vi,s in zip(v,shifts)):continue
  if any(all(sm!=-1 or all((c[i,dual[i],m]+k*v[i]*v[dual[i]]*v[m])%2==0 for i in range(6)) for m,sm in enumerate(si)) for si in sig):return r
 return None
def high(allrows):
 out=[];ct=Counter()
 for ab,p,h,X in allrows:
  ss=list(sigs(ab,p,h,X));ct['signed']+=bool(ss)
  if ss and aff(ab,p,h,X,ss) is not None:out.append((ab,p,h,X,ss))
 assert ct=={'signed':10} and Counter((a,p[:2]) for a,p,*_ in out)=={((8,8),(15,3)):4,((6,6),(20,4)):2}
 print('Large-height signed frames:',ct, 'affine frames:',len(out))
 return out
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
 assert ct=={'exact':17,'signed':12} and not out
 print('Finite-height checks:',ct,'survivors:',len(out));return out

def last_frame(high_records):
    for ab,p,h,X,signs in high_records:
        G,H,v,Q,chi,parts,A,t0,dual=X
        assert H is None and G[0]==1
        if ab==(6,6):continue
        if any(x%2 for x in G[2]):continue
        assert ab==(8,8) and h==F(5,12) and Q==60 and t0==(F(1,5),0)
        assert v==(0,3,5,4,1,3) and A==tuple(F(x,5) for x in (5,1,0,3,-3,-4))
        c=base(ab,p,h,X);z=bezout(v)
        assert -sum(z[i]*z[j]*z[k]*q for (i,j,k),q in c.items())%1==F(59,75)
        x=(1,0);res=[]
        for n in range(1,601):
            x=tuple(y%300 for y in mul(x,(0,1)))
            if n%30==15 and (2*x[0]+x[1])%300==236:res.append(n)
        assert x==(1,0) and res==[45,165,285,405,525]
        def mod3(x):return x.numerator*pow(x.denominator,-1,3)%3
        alpha=mul(t0,power((0,1),5))
        da=[(F(hi)+alpha[0]*vi) for hi,vi in zip(A,v)]
        assert [r for r in (-1,0,1) if all(mod3(y+2*a+b+r*b)==0 for y,(a,b) in zip(da,chi))]==[-1]
if __name__=='__main__':
    f=scan()
    assert len(f)==30
    last_frame(high(f))
    low(f)
