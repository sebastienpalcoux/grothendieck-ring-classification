"""Exhaust the cubic degree in the rank-six dimension window 303 < D <= 600."""
from math import isqrt,gcd
from fractions import Fraction as F
from functools import cache
from collections import defaultdict
def packet(cube,bound):
 a,b=cube
 disc=a*a*b*b-4*(a**3+b**3)+18*a*b-27
 if disc<=0 or isqrt(disc)**2!=disc or a==b:return
 delta=isqrt(disc)
 # For positive a,b and discr>0 the roots of the cubic are positive:
 # its value at -x is negative for all nonnegative x.
 for sg in (-1,1):
  A=3+a+b;C=(9+6*(a+b)+a*b+sg*delta)//2
  assert 2*C==9+6*(a+b)+a*b+sg*delta
  if C<=0:continue
  for m in range(A+1,3*bound+1):
   if (m*m*C)%(A*A) or (m**3*C)%(A**3):continue
   d=m*m*C//(A*A); n=m**3*C//A**3
   if min(3*bound-m,3*bound*bound-2*m*bound+d,bound**3-m*bound**2+d*bound-n)<0:continue
   yield (m,d,n),(cube,sg)
@cache
def triples(mass,bound):
 out=[]
 for h in range(max(3,int(1/mass)+1), min(bound,int(3/mass))+1):
  rem=mass-F(1,h)
  for j in range(max(h,int(1/rem)+1),min(bound,int(2/rem))+1):
   k=1/(rem-F(1,j))
   if k.denominator==1 and j<=k<=bound:out.append((h,j,int(k)))
 return tuple(out)
def ceiling(pol,bound):
 m,d,n=pol
 return min(3*bound-m,3*bound*bound-2*m*bound+d,bound**3-m*bound**2+d*bound-n)>=0
def cubic_packets(bound=600):
 info={}; masses=defaultdict(list)
 for a in range(4,bound+3):
  for b in range(a+1,bound+3):
   for pol,aux in packet((a,b),bound):
    info[pol]=aux;masses[F(pol[1],pol[2])].append(pol)
 print('all spectra',len(info),'units',len(set(v[0] for v in info.values())),flush=True)
 keep={}
 for pol,aux in info.items():
  if ceiling(pol,303):continue
  s=F(pol[1],pol[2])
  a,b=aux[0]; A=3+a+b
  rational=triples(1-s,bound)
  # Positivity Galois conjugate when the complementary rows cannot supply spherical field K.
  # In the rational case the spherical orbit outside the FP orbit is possible only at three equal codegrees.
  good=[]
  for fs in rational:
   if len(set(fs))==1:good.append(fs);continue
   # D/f integral at each f
   if all(all(val%f**(j+1)==0 for j,val in enumerate(pol)) for f in fs):
    good.append(fs)
  # Other cubic factors: same field, filters later
  other=masses.get(1-s,())
  if good or other:keep[pol]=(aux,good,other)
 print('above 303 survivors',len(keep),'rational',sum(bool(v[1]) for v in keep.values()),'double',sum(bool(v[2]) for v in keep.values()))
 return keep,info

from sympy import Matrix,eye,trace,Poly,Symbol,Rational as R
from sympy.polys.numberfields.basis import round_two

@cache
def setup(ab):
 a,b=ab; x=Symbol('x')
 P=Poly(x**3-a*x*x+b*x-1,x); order,disc=round_two(P)
 U=Matrix([[0,0,1],[1,0,-b],[0,1,a]])
 basis=order.matrix.to_Matrix()/order.denom
 mats=[sum((basis[i,j]*U**i for i in range(3)),Matrix.zeros(3)) for j in range(3)]
 T=Matrix(3,3,lambda i,j:trace(mats[i]*mats[j])); inv=T.inv()
 assert disc==T.det() and basis[:,0]==Matrix([1,0,0])
 d=isqrt(P.discriminant());pr=3*U*U-2*a*U+b*eye(3)
 alphas={}
 for sign in (-1,1):
  z=(a*eye(3)-U+sign*d*pr.inv())/2
  m=eye(3)+U+z.inv()
  Cp=int(m.det());assert int(m.trace())==3+a+b
  alphas[Cp]=(m,inv*Matrix(3,3,lambda i,j:trace(m*mats[i]*mats[j]))*inv)
 return isqrt(disc),alphas,basis,T,mats,U
def filter_rows(raw,info):
 l=[]
 for pol,(aux,rat,other) in raw.items():
  a,b=aux[0];A=3+a+b;m,d,n=pol;s=F(d,n);C=int(d*s*s)
  cond,alpha,basis,T,mats,U=setup(aux[0])
  if n%(cond*cond):continue
  V=s*s*(1-3*F(A,C))
  if cond*V>1:continue
  DM,Gram=alpha[C]
  gram=Gram/R(s.numerator,s.denominator)
  if any(z.q!=1 for z in gram):continue
  nx=(m,d,n)
  good=[fs for fs in rat if (
      all(all(val%f**(j+1)==0 for j,val in enumerate(pol)) for f in fs) or
      (len(set(fs))==1 and all(z%n==0 for z in [d*fs[0],m*fs[0]**2,fs[0]**3])))]
  o=[]
  for pp in other:
   a2,b2=info[pp][0];B=3+a2+b2
   s2=1-s;C2=int(pp[1]*s2*s2);cd2=setup((a2,b2))[0]
   if cd2!=cond or pp[2]%(cond*cond):continue
   if V+s2*s2*(1-3*F(B,C2))>F(1,cond):continue
   if pp[2]%n and n%pp[2]:continue
   o.append(pp)
  if good or o:l.append((pol,aux,cond,gram,good,o))
 print('Gram survivors',len(l),'fields',[(q,len([r for r in l if r[2]==q])) for q in sorted({r[2] for r in l})],flush=True)
 return l

def unit_gram(pol,aux,cond,gram):
 ab,sg=aux; A=3+sum(ab); m,d,n=pol;s=R(d,n);C=int(d*s*s)
 cd,alphas,bas,T,w,U=setup(ab);a,b=ab
 D=alphas[C][0]/s; delta=isqrt(a*a*b*b-4*(a**3+b**3)+18*a*b-27)
 sig=(a*eye(3)-U+delta*(3*U*U-2*a*U+b*eye(3)).inv())/2
 UL=Matrix.hstack(*(U**j*Matrix([1,0,0]) for j in range(3)))
 coef=UL.inv()*D[:,0]
 D1=sum((coef[j]*sig**j for j in range(3)),Matrix.zeros(3)); D2=m*eye(3)-D-D1
 ell=[Matrix([trace(W*(g.inv()-D.inv())) for W in w]) for g in (D1,D2)]
 dots=[(x.T*gram*y)[0] for x in ell for y in ell]
 tests=[e for leng in ell for e in gram*leng]+dots
 return ell,dots,all(x.q==1 for x in tests) and min(dots)>=-1

def check():
 raw,info=cubic_packets(600)
 survivors=filter_rows(raw,info)
 assert len(info)==1911 and len(raw)==349 and len(survivors)==24
 assert all(not o for _,_,_,_,_,o in survivors)
 final=[]
 for pol,aux,cond,gram,good,_ in survivors:
  ell,dots,ok=unit_gram(pol,aux,cond,gram)
  if ok:final.append((pol,good,dots))
 assert final==[((585,8450,21125),[(5,5,5)],[5,15,15,55])]
 print("Unique cubic spectrum and reciprocal profile in 303<D<=600:",final)
if __name__=='__main__':check()
