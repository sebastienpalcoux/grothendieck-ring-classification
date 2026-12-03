"""Exact two-mode strip bound for the two residual cyclic quartic profiles."""
from fractions import Fraction as F
from itertools import combinations,product
try:
 from r9_hecke_vertices import polygon,invsqrt
except ImportError:
 from verify_hecke_vertices import polygon,invsqrt
R=2000;K=8*R
def factors():
 out=[]
 for f,k in ((5,2),(15,1)):
  pp=polygon() if k==1 else [(1,0),(-1,0)]; atoms=[]; points=[]
  lo,hi=invsqrt(f)
  for x,y in pp:
   v=[]
   for t in x,y:
    n=round(t*R*(lo+hi)/2)
    assert max(abs(F(n,R)-t*lo),abs(F(n,R)-t*hi))<F(51,100*R);v.append(n)
   points.append(v)
  if k==1:
   for i,(x,y) in enumerate(points):
    v,w=points[(i+1)%len(points)]
    assert all((v-x)*(yy-y)-(w-y)*(xx-x)>0 for j,(xx,yy) in enumerate(points) if j not in (i,(i+1)%len(points)))
  for a,b in [(2,1),(-1,1),(0,-1)]:
   for x,y in points:
    rot=[x,-y,-x,y] if k==1 else [x,-x,x,-x];m=2 if k==1 else 1
    atoms.append(tuple(m*a*v for v in rot)+tuple(2*m*b*v for v in rot[1:]+rot[:1]))
  l=len(pp)
  def compatible(i,j):return i//l!=j//l or abs(i-j) in (1,l-1)
  faces=[[ (p,()) for p in atoms ],[],[]]
  for i,j in combinations(range(len(atoms)),2):
   if compatible(i,j): faces[1].append((atoms[i],(tuple(y-x for x,y in zip(atoms[i],atoms[j])),)))
  for i,j,h in combinations(range(len(atoms)),3):
   if k==2 or (compatible(i,j) and compatible(i,h) and compatible(j,h)):
    faces[2].append((atoms[i],tuple(tuple(y-x for x,y in zip(atoms[i],atoms[z])) for z in (j,h))))
  out.append(faces)
 return out

def scoreprofile(factors,s,q):
 strips=((-4,5),(-44,44)); assert (K*s/4).denominator==(K*q/4).denominator==1
 base0,base4=int(K*s/4),int(K*q/4);best=hits=0
 if s==F(3,5): pm,wm,wl=(117,153,180),(387,211,260),(241,73,114)
 else: pm,wm,wl=(92,153,218),(409,211,278),(346,173,214)
 def check(base,ds,nums,den):
  nonlocal best,hits
  hits+=1;n=[den*b+sum(a*v[j] for a,v in zip(nums,ds)) for j,b in enumerate(base)];dd=K*den;score=0
  for j in range(1,4):
   p,w=n[j],n[j+4]; assert 1000*p>=pm[j-1]*dd and wl[j-1]*dd<=1000*w<=wm[j-1]*dd
   score+=(10**4*w*w+p*dd-1)//(p*dd)
  best=max(best,score)
 for m in range(3):
  for n in range(3-m):
   tri=max(m,n)==2
   for (p,ps),(r,rs) in product(factors[0][m],factors[1][n]):
    ds=ps+rs;base=tuple((base0 if j<4 else base4)+x+y for j,(x,y) in enumerate(zip(p,r)))
    if any(base[k]+sum(min(0,d[k]) for d in ds)>hi or base[k]+sum(max(0,d[k]) for d in ds)<lo for k,(lo,hi) in zip((0,4),strips)):continue
    if m+n==0:check(base,ds,(),1)
    elif m+n==1:
     a,=ds
     for k,l in ((0,0),(4,1)):
      for h in strips[l]:
       x=h-base[k];v=a[k]
       if not v:continue
       if v<0:x,v=-x,-v
       if not 0<=x<=v:continue
       w=v*base[4-k]+x*a[4-k];lo,hi=strips[1-l]
       if lo*v<=w<=hi*v:check(base,ds,(x,),v)
    else:
     a,b=ds;d=a[0]*b[4]-a[4]*b[0]
     if not d:continue
     for hp,hv in product(*strips):
      u,v=hp-base[0],hv-base[4];x=u*b[4]-v*b[0];y=a[0]*v-a[4]*u
      if d<0:x,y=-x,-y
      z=abs(d)
      if 0<=x<=z and 0<=y<=z and (not tri or x+y<=z):check(base,ds,(x,y),z)
 d=F(4,K)
 assert 4+K*F(1,10**6)<5 and (K**2)*F(6,10**6)<40**2
 drift=0
 for a,b in zip(pm,wm):
  a,b=F(a,1000),F(b,1000)
  drift+=(2*b*d+d*d)/(a-d)+b*b*d/(a*(a-d))
 if s==F(3,5):
  assert (hits,best)==(13284,11989) and F(best,10000)+drift<F(121,100)
  assert F(28,5)-F(121,100)>(2+F(1,1000))**2
 else:
  assert (hits,best)==(4165,21431) and F(best,10000)+drift<F(2153,1000)
  assert F(1907,1000)**2>F(40,11)
  assert F(29,5)-F(2153,1000)>(F(1907,1000)+F(16,11000))**2
 print(s,q,'feasible intersections',hits,'rounded variance bound',F(best,10000))
if __name__=='__main__':
 fs=factors()
 for s,q in [(F(3,5),F(3,5)),(F(11,20),F(4,5))]:scoreprofile(fs,s,q)
