"""Semisimple tree recoupling over the certified WZW-coefficient intervals."""
from functools import cache
from itertools import product
from r9_bridge_constants import E, Z, J, C, M as Lproduct
from r9_bridge_interval import Ball, Sparse, rat, zero, enc, Fs, RR, UNIT
objf=E.of
def S(*x):return ('s',*x)
def T(x,y):return ('t',x,y)
def atom(o):return isinstance(o[0],int)
def prodobj(o):return o[0]=='t'
@cache
def bas(o):
 if atom(o):return {o:(0,)}
 d={}
 if o[0]=='s':
  for i,a in enumerate(o[1:]):
   for k,v in bas(a).items():d.setdefault(k,[]).extend((i,j) for j in range(len(v)))
 else:
  _,a,b=o
  for i,u in bas(a).items():
   for j,v in bas(b).items():
    for k in objf(i,j):
     d.setdefault(k,[]).extend((i,x,j,y) for x,y in product(range(len(u)),range(len(v))))
 return {k:tuple(v) for k,v in d.items()}
@cache
def pos(o):return {k:{i:j for j,i in enumerate(v)} for k,v in bas(o).items()}
class M:
 def __init__(self,x,y,m):self.x=x;self.y=y;self.m=m
 def __matmul__(self,f):
  assert self.x==f.y,(self.x,f.y)
  return M(f.x,self.y,{k:a@f.m[k] for k,a in self.m.items() if k in f.m})
 def adj(self):return M(self.y,self.x,{k:v.adj() for k,v in self.m.items()})
def mat(x,y,gen):
 d={}
 for k,s,t,v in gen:
  if not isinstance(v,Ball):v=rat(v)
  if v.exactzero():continue
  D=d.setdefault(k,{});D[t,s]=D.get((t,s),zero)+v
 return M(x,y,{k:Sparse(v.items()) for k,v in d.items()})
@cache
def Id(x):return M(x,x,{k:Sparse(((i,i),rat(1)) for i in range(len(v))) for k,v in bas(x).items()})
def terms(f):
 for k,m in f.m.items():
  for (t,s),v in m.d.items():yield k,s,t,v
def ten(f,g):
 x,y=T(f.x,g.x),T(f.y,g.y);X,Y=pos(x),pos(y)
 z=list(terms(g))
 def gen():
  for a,s,t,v in terms(f):
   for b,h,l,w in z:
    for k in objf(a,b):
     yield k,X[k][(a,s,b,h)],Y[k][(a,t,b,l)],v*w
 return mat(x,y,gen())
@cache
def assoc(a,b,c):
 x,y=T(T(a,b),c),T(a,T(b,c));Y=pos(y)
 def gen():
  for t,V in bas(x).items():
   for n,(p,z,k,h) in enumerate(V):
    i,l,j,m=bas(T(a,b))[p][z]
    for q in objf(j,k):
     if t in objf(i,q):
      F=Fs(i,j,k,t,p,q)
      if not F.exactzero():
       v=pos(T(b,c))[q][(j,m,k,h)];yield t,n,Y[t][(i,l,q,v)],F
 return mat(x,y,gen())
@cache
def braid(a,b):
 x,y=T(a,b),T(b,a)
 return mat(x,y,((k,s,pos(y)[k][(j,v,i,u)],RR(i,j,k)) for k,V in bas(x).items() for s,(i,u,j,v) in enumerate(V)))
@cache
def unit(a,left):
 x=T(Z,a) if left else T(a,Z)
 return mat(x,a,((k,s,(y if left else x),1) for k,V in bas(x).items() for s,(i,x,j,y) in enumerate(V)))
@cache
def embed(Sum,i):
 a=Sum[i+1];return mat(a,Sum,((k,j,pos(Sum)[k][(i,j)],1) for k,V in bas(a).items() for j in range(len(V))))
@cache
def normal(o):
 """Canonical right-associated tree, treating sums and all simples as leaves, with strict tensor unit."""
 if not prodobj(o):return Id(o)
 a,b=o[1:];f=normal(a);g=normal(b);x,y=f.y,g.y;h=ten(f,g)
 if x==Z:return unit(y,True)@h
 if y==Z:return unit(x,False)@h
 if not prodobj(x):return h
 q,r=x[1:];h=assoc(q,r,y)@h
 return ten(Id(q),normal(T(r,y)))@h
@cache
def iso(x,y):
 if x==y:return Id(x)
 f=normal(x);g=normal(y);assert f.y==g.y,(x,y,f.y,g.y)
 return g.adj()@f
def stack(x,y,fs):
 d={}
 for k in bas(y).keys() & bas(x).keys():
  q=[f.m[k] for f in fs if k in f.m]
  if q:d[k]=sum(q[1:],q[0])
 return M(x,y,d)
def scaled(f,z):return M(f.x,f.y,{k:v*z for k,v in f.m.items()})
L=S(*C)
delta=mat(L,T(L,L),((c,0,pos(T(L,L))[c][(a,0,b,0)],enc(v).conj()) for (a,b,c),v in Lproduct.items()))
eps=embed(L,0).adj()
def cid(x):return unit(x,True)@ten(eps,Id(x))
def free(f):return f@cid(f.x)
def comp(f,g):
 """Co-Kleisli composition f after g, with a left coalgebra."""
 _,l,x=g.x;assert f.x==T(L,g.y)
 return f@ten(Id(L),g)@assoc(L,L,x)@ten(delta,Id(x))
def tens(f,g):
 _,l,x=f.x;_,l,y=g.x;w=T(x,y)
 # L(xy) → (LL)(xy) → L(Lx)y → L(xL)y → (Lx)(Ly)
 a=ten(delta,Id(w));b=iso(a.y,T(T(L,T(L,x)),y))@a
 c=ten(ten(Id(L),braid(x,L).adj()),Id(y))@b
 return ten(f,g)@iso(c.y,T(T(L,x),T(L,y)))@c
def basis(x,y):
 return [mat(x,y,[(k,s,t,1)]) for k in sorted(bas(x).keys()&bas(y).keys()) for s in range(len(bas(x)[k])) for t in range(len(bas(y)[k]))]
