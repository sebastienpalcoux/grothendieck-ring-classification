"""Directed interval certificates for the Ising and rank-eight Morita algebras."""
from fractions import Fraction
from r9_bridge_category import *
from r9_bridge_interval import ii, BITS
from r9_bridge_constants import raw, verify as check_L
Pindices=E.P;labs=E.labs;jset=E.jset;two=E.two;g=E.g
P=S(*(labs[i] for i in Pindices));V=S(Z,T(P,P))
the=(enc(E.roots[28]),rat(1))
a=mat(P,P,((k,0,0,the[i]) for i,k in enumerate(P[1:])))
def configure(rank_eight, plain=False):
 """Choose the exterior coefficient and its two sets of trivalent paths."""
 global N,NN,NNP,K3,A1,pair,cub
 N=(Z if plain else (0,2)) if rank_eight else S(Z,(2,0))
 NN=T(N,N);NNP=T(NN,P);K3=T(NN,N)
 A0=T(L,Z);A1=T(L,N)
 pair0=basis(A0,NN)
 assert len(pair0)==(1 if rank_eight else 2)
 pair=stack(A0,NN,pair0)
 cub=basis(A1,NNP)
def left(f,z):
 """Apply the module map f to the first argument of a pair."""
 x=f.x[2];return ten(f,Id(z))@iso(T(L,T(x,z)),T(T(L,x),z))
def right(z,f):
 """Apply the module map f to the second argument of a pair."""
 x=f.x[2];x0=T(L,T(z,x));b=ten(braid(z,L).adj(),Id(x))@iso(x0,T(T(L,z),x))
 return ten(Id(z),f)@iso(b.y,T(z,T(L,x)))@b
def post(f,g):return g@iso(f.y,g.x)@f
def orbitB():
 data=E.inp
 def cv(z):return enc(E.real(E.rootpart(z)))
 def basis_pair(k):
  t=labs[k];q=[(None,None,0)] if k==0 else [];q.extend(two(k));res=[]
  for i,j,h in q:
   label=g(t,h);term=0 if i is None else 1;block=V[1+term]
   pn=0 if i is None else pos(block)[label][(labs[i],0,labs[j],0)]
   vi=pos(V)[label][(term,pn)];l= C[h];x=T(L,t);hin=pos(x)[label][(l,0,t,0)]
   b=mat(x,V,[(label,hin,vi,(-1)**h)])
   # homogeneous inverse of this isometry for the simple-current action
   X=T(L,V);src=pos(X)[t][(l,0,label,vi)]
   bi=mat(X,t,[(t,src,0,(-1)**h)])
   test=comp(bi,b).m[t].d[0,pos(T(L,t))[t][(Z,0,t,0)]]
   sign=1 if test.a>0 else -1
   assert (test-rat(sign)).norm()<UNIT//10**20
   # The coefficient is a fixed simple-current F-symbol, hence exactly +1 or -1.
   res.append((b,scaled(bi,sign)))
  return res
 coeff=[]
 for u,k in enumerate(jset):
  Cc=basis_pair(k)
  bs=data['matrices'][str(k)] if isinstance(data['matrices'],dict) else data['matrices'][u]
  for (i,(b,_)),(j,(_,bi)) in product(enumerate(Cc),repeat=2):
   p,q=bs[i][j];z=cv(p)+ii*cv(q)
   if not z.exactzero():coeff.append(scaled(comp(b,bi),z))
 return stack(T(L,V),V,coeff)
def extpaths(f):
 # after the outer trivalent, insert a second copy of f to either side
 r=left(right(N,f),P)
 l=left(left(f,N),P)
 swap=ten(ten(Id(NN),braid(P,N)),Id(P))
 l=post(l,swap)
 inc=ten(Id(K3),embed(V,1))
 return post(l,inc),post(r,inc)
def constpaths():
 p=left(pair,N);p=p@iso(T(L,N),p.x)
 q=right(N,pair);q=q@iso(T(L,N),q.x)
 inc=ten(Id(K3),embed(V,0))
 return post(p,inc),post(q,inc)

def difference(f,g):
 d=stack(f.x,f.y,[f,scaled(g,-1)]);return sum(v.norm() for k,i,j,v in terms(d))
def evaluate(rank_eight=False):
 configure(rank_eight)
 scaled_coefficients=[(502863144522,502863144522)] if rank_eight else raw['cubic']
 assert len(cub)==len(scaled_coefficients)==(1 if rank_eight else 41)
 assert sum(a*a+b*b for a,b in scaled_coefficients)<7*10**24
 coeff=[rat(Fraction(a,10**12))+ii*rat(Fraction(b,10**12)) for a,b in scaled_coefficients]
 f=stack(A1,NNP,[scaled(w,v) for w,v in zip(cub,coeff)])
 # At the unit output the associator carries the scalars a.
 l=comp(left(f,N),pair)
 l=post(l,ten(Id(NN),braid(P,N)))
 l=post(l,ten(Id(K3),a))
 r=comp(right(N,f),pair);r=iso(r.y,l.y)@r
 e0=difference(l,r)
 # At the exterior output the associator acts by B across the two paths.
 l0,r0=constpaths();l1,r1=extpaths(f)
 l=stack(l0.x,l0.y,[l0,comp(l1,f)])
 r=stack(r0.x,r0.y,[r0,comp(r1,f)])
 e1=difference(comp(right(K3,orbitB()),l),r)
 print('Sum of coefficient enclosures (decimal upper bounds, in units of 10^(-12)):',*[-((-v*10**12)//UNIT) for v in [e0,e1]])
 assert max(e0,e1)*10**7<UNIT
 # The free L-module operator norm is at most sqrt(dim L)<5 times the Frobenius
 # norm of the input morphism. Both outputs separately satisfy 5e-7.
def exclude_other_scalar_algebra():
 """The affine equation for a square of one cubic scalar has inconsistent rows."""
 configure(True,plain=True)
 assert len(cub)==1
 f=cub[0]
 b=right(K3,orbitB())
 l,r=constpaths()
 const=stack(l.x,l.y,[comp(b,l),scaled(r,-1)])
 l,r=extpaths(f)
 quad=stack(const.x,const.y,[comp(b,comp(l,f)),scaled(comp(r,f),-1)])
 def coordinates(morphism):
  return {(k,s,t):v for k,s,t,v in terms(morphism)}
 import itertools
 from r9_bridge_interval import zero
 c,h=coordinates(const),coordinates(quad)
 for i,j in itertools.combinations(sorted(c.keys()|h.keys()),2):
  minor=c.get(i,zero)*h.get(j,zero)-c.get(j,zero)*h.get(i,zero)
  if abs(minor.a)+abs(minor.b)-minor.r>UNIT:
   print('Incompatible scalar equations for 1+y at rows',i,j)
   return
 raise AssertionError('Missing nonzero scalar obstruction')

if __name__=='__main__':
 import argparse
 parser=argparse.ArgumentParser(description=__doc__)
 parser.add_argument('--rank-eight',action='store_true',help='check the 1+gy algebra')
 args=parser.parse_args()
 check_L()
 evaluate(args.rank_eight)
 if args.rank_eight:exclude_other_scalar_algebra()
