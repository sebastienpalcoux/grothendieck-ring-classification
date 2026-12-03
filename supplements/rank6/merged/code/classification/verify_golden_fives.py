"""Exact fixed and large height tests for the two golden pairs with short codegrees 5,5."""
from collections import Counter
from math import isqrt,gcd
from itertools import product
from functools import reduce,lru_cache
from fractions import Fraction as F
from verify_golden_common_heights import dot
from verify_golden_common import plus,mul,conj,scale,power
from verify_golden_common_finite import sign5,sqrtq
def spectra():
 for L in range(5,2001,5):
  for y in range(1,L//2+1):
   if (L-y)%2 or 5*y*y>(2000-L)**2:continue
   N=(L*L-5*y*y)//4
   if N<=0 or L*L%N:continue
   j=F(L,N);h=F(3,5)-j
   if h<=0 or max(F(),h-F(2,3500))**2+F(5*y*y,N*N)>F(1,5):continue
   yield L,y,N
@lru_cache(None)
def vec(typ,s,w,x,y,z):
 if typ=='r': return w,x,y,z,s*(w+s*x+y-z),s*(w+s*x-y+z)
 return w,s*w+x,x,x,y,z
def shrows(typ,s):
 if typ=='r':return ((1,s,1,-1,-s,0),(1,s,-1,1,0,-s))
 return ((2,-2*s,s,s,0,0),(0,0,1,-1,0,0))
@lru_cache(None)
def shell(typ,s,v,n):
 if n<0:return []
 out=[];rad=isqrt(n)
 if typ=='r':
  pairs={}
  for y,z in product(range(-rad,rad+1),repeat=2):
   q=y*y+z*z+2*(y-z)**2
   if q<=n:pairs.setdefault(q,[]).append((y,z))
  for x in range(-rad,rad+1):
   for y,z in pairs.get(n-v*v-x*x-2*(v+s*x)**2,[]):out.append(vec(typ,s,v,x,y,z))
 else:
  pairs={}
  for y,z in product(range(-rad,rad+1),repeat=2):
   q=y*y+z*z
   if q<=n:pairs.setdefault(q,[]).append((y,z))
  for x in range(-rad,rad+1):
   for y,z in pairs.get(n-v*v-(s*v+x)**2-2*x*x,[]):out.append(vec(typ,s,v,x,y,z))
 return out
def frames(L,y,N):
 J=((L-y)//2,y);Ji=scale(conj(J),F(1,N));j=F(L,N);h=F(3,5)-j
 for typ,s in product(('r','k'),(-1,1)):
  short=shrows(typ,s);sh=tuple(sum(t) if typ=='r' else t[0] for t in zip(*short))
  dirs=[vec(typ,s,0,*c) for c in ((1,0,0),(0,1,0),(0,0,1))]
  As=shell(typ,s,1,J[0]-L//5);Bs=shell(typ,s,0,L//5)
  for B in Bs:
   Y=[dot(B,v) for v in dirs]
   for A in As:
    if 2*dot(A,B)!=y-L//5:continue
    X=[dot(A,v) for v in dirs];abc=[X[(i+1)%3]*Y[(i+2)%3]-X[(i+2)%3]*Y[(i+1)%3] for i in range(3)]
    v=vec(typ,s,0,*abc);g=reduce(gcd,v)
    if g==0:continue
    if max(v)<=0:v=tuple(-z for z in v)
    if min(v)<0:continue
    v=tuple(z//g for z in v);Q=dot(v,v);chi=tuple(zip(A,B));parts=[mul(z,Ji) for z in chi]
    H=tuple((F(i==0)-F(sh[i],5)-2*x-b)/h for i,(x,b) in enumerate(parts))
    if any(not vv and (hh<1 or hh.denominator!=1 or hh==1 and (bb or abs(aa)!=1)) for hh,vv,(aa,bb) in zip(H,v,chi)):continue
    root=sqrtq(1/(h*Q));w=sqrtq(1/(5*h*Q))
    if root is None and w is None:continue
    t0=(root,0) if root is not None else scale((-1,2),w)
    assert dot(v,H)==0
    yield typ,s,short,v,Q,chi,parts,H,t0
def audit():
 ct=Counter();out=[]
 spec=list(spectra());print('spectra',len(spec),flush=True)
 for L,y,N in spec:
  for X in frames(L,y,N):
   ct[L,y]+=1;out.append(((L,y,N),X))
 print('frames',len(out),ct,flush=True);return out
def shortcube(typ,rs,i,k,l):
 A,B=rs
 if typ=='r':return F(A[i]*A[k]*A[l]+B[i]*B[k]*B[l],5)
 return F(A[i]*A[k]*A[l]+5*(A[i]*B[k]*B[l]+A[k]*B[i]*B[l]+A[l]*B[i]*B[k]),20)
def high_ind(p,X):
 L,y,N=p;typ,s,rs,v,Q,chi,parts,H,t0=X;h=F(3,5)-F(L,N)
 e=(1,0,0,0,0,0);Dlo=F(10**8); small=F(2,Dlo)
 ans=[]
 for t in product((-1,1),repeat=2) if typ=='k' else [(1,1)]:
  sig=(1,1,1,1)+t
  def ok(s,k,slack,err):
   g=1-slack*(max(F(),h-small)**2+F(5*y*y,N*N))
   if g<=0:return False
   u=-h*dot(s,H);V=dot(s,[w[1] for w in parts]);minu=max(F(),abs(u)-err)
   if minu*minu>5*k*k*g*g:return False
   gdot=max(F(),abs(h*u+F(5*y,N)*V)-h*err-small*(abs(u)+err))
   return minu*minu/5+V*V+slack*gdot*gdot/(5*g)<=k*k*g
  if all(ok(ss,k,slack,F(2*m,10000)) for ss,k,slack,m in [
    (e,F(1,4),1,1),(sig,F(1,4),1,3),
    (tuple(a+b for a,b in zip(e,sig)),F(1,2),1,3),
    (tuple(a-b for a,b in zip(e,sig)),F(1,2),1,3),
    (tuple(a+4*b for a,b in zip(e,sig)),F(1),2,11)]):
   ans.append(sig)
 return ans
def affine_five(p,X,sigs):
 from verify_quadratic_lowmass import bezout
 L,y,N=p;typ,s,rs,v,Q,chi,parts,H,t0=X;J=((L-y)//2,y);Ji=scale(conj(J),F(1,N));h=F(3,5)-F(L,N)
 def base(i,k,l):
  a,b=mul(Ji,mul(chi[i],mul(chi[k],chi[l])))
  return 2*a+b+shortcube(typ,rs,i,k,l)+h*H[i]*H[k]*H[l]+(H[i]*v[k]*v[l]+H[k]*v[i]*v[l]+H[l]*v[i]*v[k])/Q
 z=bezout(v);allidx=list(product(range(6),repeat=3))
 r=-sum(z[i]*z[k]*z[l]*base(i,k,l) for i,k,l in allidx if z[i]*z[k]*z[l])%1
 bases={(i,k,l):base(i,k,l)+r*v[i]*v[k]*v[l] for i,k,l in allidx}
 if any(b.denominator>1 or (not v[i]*v[k]*v[l] and b<0) for (i,k,l),b in bases.items()):return []
 a,b=(h*Q).as_integer_ratio(); B=[bb for aa,bb in chi];shift=[F(5*y,N)*z for z in B]
 if any(not vi and z+(i==0)<0 for i,(vi,z) in enumerate(zip(v,shift))):return []
 out=[]
 for k in range(2*b):
  if any((a*(r+k)*vi/b+z).denominator!=1 for vi,z in zip(v,shift)):continue
  neg={m for m in range(6) if any((bases[i,i,m]+k*v[i]**2*v[m])%2 for i in range(6))}
  sig=[sg for sg in sigs if all(sg[m]!=-1 for m in neg)]
  if sig:out.append((r+k,2*b,sig))
 return out
def high_scan():
 ct=Counter(); out=[]
 for p in spectra():
  for X in frames(*p):
   sigs=high_ind(p,X)
   if not sigs:continue
   ct['indicator']+=1
   signs=affine_five(p,X,sigs)
   if not signs:continue
   ct['affine']+=1;out.append((p,X,signs))
 print('high',ct,Counter(x[0][:2] for x in out));return out
def small_scan():
 ct=Counter();out=[]
 for p in spectra():
  L,y,N=p;J=((L-y)//2,y);Ji=scale(conj(J),F(1,N));h=F(3,5)-F(L,N)
  frames0=list(frames(*p))
  for n in range(1,20):
   D=scale(plus((1,0),power((1,1),n)),1/h)
   if sign5(plus(D,(-3500,0)))<=0 or sign5(plus(D,(-10**8,0)))>=0:continue
   if any(z.denominator>1 or z%5 for z in D):continue
   if any(z.denominator>1 for z in mul(D,Ji)):continue
   DN=mul(D,conj(D))[0];Di=scale(conj(D),1/DN);g=1-5*(F(D[1],DN)**2+F(y,N)**2)
   if 1-g>F(1,5):continue
   ct['spectra']+=1
   for X in frames0:
    typ,s,rs,v,Q,chi,parts,H,t0=X;t=mul(t0,power((0,1),n))
    if mul(t,conj(t))!=(-1/(h*Q),0):continue
    d=[plus((hh,0),scale(t,vv)) for hh,vv in zip(H,v)]
    if any(a.denominator>1 or b.denominator>1 or b<0 or 2*a+b<0 or sign5(plus((a,b),(-1,0)))<0 for a,b in d):continue
    ct['integral rows']+=1
    e=(1,0,0,0,0,0);Vd=[mul(z,Di)[1] for z in d];Vj=[z[1] for z in parts]
    def ok(ss,k,slack):
     a,b=dot(Vd,ss),dot(Vj,ss);G=1-slack*(1-g)
     return a*a<=k*k*G*G and a*a+b*b+slack*5*(F(D[1],DN)*a+F(y,N)*b)**2/G<=k*k*G
    sigs=[]
    for tail in (product((-1,1),repeat=2) if typ=='k' else [(1,1)]):
     sig=(1,1,1,1)+tail
     if all(ok(ss,k,l) for ss,k,l in [(e,F(1,4),1),(sig,F(1,4),1),(tuple(a+b for a,b in zip(e,sig)),F(1,2),1),(tuple(a-b for a,b in zip(e,sig)),F(1,2),1),(tuple(a+4*b for a,b in zip(e,sig)),F(1),2)]):sigs.append(sig)
    if not sigs:continue
    ct['moment']+=1
    def C(i,k,l):
     z=shortcube(typ,rs,i,k,l)
     for row,inv in ((d,Di),(chi,Ji)):
      a,b=mul(inv,mul(row[i],mul(row[k],row[l])));z+=2*a+b
     return z
    if any(z<0 or z.denominator>1 for z in (C(i,k,l) for i,k,l in product(range(6),repeat=3))):continue
    if not any(all(sig[k]>0 or all(C(i,i,k)%2==0 for i in range(6)) for k in range(6)) for sig in sigs):continue
    ct['parity']+=1
    if DN%3:
     nu=[F(e[i])+h*(2*t[0]+t[1])*v[i]+F(5*y,N)*chi[i][1] for i in range(6)]
     if any(nu[i]>C(i,i,i) or -2*nu[i]>C(i,i,i) for i in range(6)):continue
    ct['pass']+=1;out.append((p,n,D,X,sigs))
 assert ct=={'spectra':32,'integral rows':118,'moment':2,'parity':2} and not out
 print('finite',ct)

def check():
 out=audit()
 assert len(out)==138 and len(list(spectra()))==33
 high=high_scan()
 assert Counter(p[:2] for p,X,sig in high)=={(20,4):2,(80,32):4}
 for (L,y,N),X,signatures in high:
  typ,s,rs,v,Q,chi,parts,H,t0=X;h=F(3,5)-F(L,N);Ji=scale(conj(((L-y)//2,y)),F(1,N))
  assert h==F(7,20) and Q==28 and v[1]==1
  a,b=mul(Ji,mul(chi[1],mul(chi[1],chi[1])))
  stationary=shortcube(typ,rs,1,1,1)+2*a+b+h*H[1]**3+3*H[1]/Q-F(5*y,N)*chi[1][1]
  assert abs(stationary)==F(33,49)
 small_scan()
if __name__=='__main__':check()


def verify_atlas_spectra():
    import json
    from pathlib import Path
    import sympy as sp

    tables = json.loads((Path(__file__).resolve().parents[1] / 'rank6_atlas_crosswalk.json').read_text())
    x = sp.symbols('x')
    matches = {}
    for row in tables['modeled'] + tables['unresolved']:
        matrices = [sp.Matrix(n) for n in row['N']]
        casimir = sum((n*n.T for n in matrices), sp.zeros(6))
        factors = casimir.charpoly(x).as_poly().factor_list()[1]
        pairs = [f for f, m in factors if f.degree() == 2 for _ in range(m)]
        if len(pairs) == 2 and all(sp.integer_nthroot(int(5*f.discriminant()), 2)[1] for f in pairs):
            assert [(f.as_expr(),m) for f,m in factors if f.degree()==1] == [(x-5,2)]
            matches[row['id']] = sorted((int(-f.nth(1)),int(f.nth(0))) for f in pairs)
    assert matches == {'R6_2_128':[(30,100),(30,100)], 'R6_3_218':[(10,20),(90,900)],
                       'R6_6_1712':[(20,80),(140,400)]}
    print('The census has three golden two-pair spectra, all of complementary codegrees 5,5.')


if __name__ == '__main__':
    verify_atlas_spectra()
