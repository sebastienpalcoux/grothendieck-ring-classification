"""Compile the five relative pentagon edges for the free rank-two Ising-semion extension.

The coefficient matrix is linear over Q(zeta_16) in 281 independent entries.
Column zero denotes the constant. Only the Python standard library is needed.
"""
from itertools import product
from pathlib import Path
from functools import cache
from collections import defaultdict
import sys, json, gzip
from r9_klein_exact_trees import *
G=(0,1)
SIG=(1,0)
B=S(SIG,SIG,(1,1),(1,1))
Q=(None,Z)
UNIT_OBJECT=(Z,None)
grades=(0,1)
def coef(i,j,k):
 if i*j:return (G,B)[k]
 return Z if k==i+j else None
@cache
def branches(x,y,k):
 return tuple((i,j) for i,j in product(grades,repeat=2)
              if x[i] and y[j] and coef(i,j,k))
@cache
def star(x,y):
 return tuple(S(*(T(T(x[i],y[j]),coef(i,j,k)) for i,j in branches(x,y,k)))
              if branches(x,y,k) else None for k in grades)
@cache
def ins(x,y,i,j,k):
 return embed(star(x,y)[k],branches(x,y,k).index((i,j)))
def cid(x):return tuple(Id(z) if z else None for z in x)
def star_map(x,y,f,g):
 xy=star(x,y)
 out=[]
 for k,t in enumerate(xy):
  if not t:out.append(None);continue
  parts=[]
  for i,j in branches(x,y,k):
   inc=ins(x,y,i,j,k)
   parts.append(inc@ten(ten(f[i],g[j]),Id(coef(i,j,k)))@inc.adj())
  out.append(stack(t,t,parts))
 return tuple(out)
def ten_to(f,g):
 x=tuple(v.x if v else None for v in f);X=tuple(v.y if v else None for v in f)
 y=tuple(v.x if v else None for v in g);Y=tuple(v.y if v else None for v in g)
 xy,XY=star(x,y),star(X,Y);out=[]
 for k,t in enumerate(xy):
  if not t:out.append(None);continue
  summands=[ins(X,Y,i,j,k)@ten(ten(f[i],g[j]),Id(coef(i,j,k)))@
            ins(x,y,i,j,k).adj() for i,j in branches(x,y,k)]
  out.append(stack(t,XY[k],summands))
 return tuple(out)
def inter(i,j,k,t,left):
 if left:return tuple(l for l in grades if coef(i,j,l) and coef(l,k,t))
 return tuple(l for l in grades if coef(j,k,l) and coef(i,l,t))
@cache
def pure(t):
 return S(*(T(coef(1,1,l),coef(l,1,t)) for l in inter(1,1,1,t,True)))
variables=[(t,lab,u,v) for t in grades for lab,basis in sorted(bas(pure(t)).items())
           for u,v in product(range(len(basis)),repeat=2)]
# print('Coefficient blocks',[(t,lab,len(basis)) for t in grades for lab,basis in sorted(bas(pure(t)).items())],flush=True)
@cache
def extraction(x,y,z,t,i,j,k,l):
 # Project the old bracketing to the tensor of the carrier xyz and the two coefficients.
 a,b,c=x[i],y[j],z[k]
 p,q=coef(i,j,l),coef(l,k,t)
 old=star(x,y)
 inc=ins(old,z,l,k,t)@ten(ten(ins(x,y,i,j,l),Id(c)),Id(q))
 xy=T(a,b); xyz=T(xy,c); pq=T(p,q)
 switch=ten(ten(Id(xy),braid(c,p).adj()),Id(q))
 return iso(switch.y,T(xyz,pq))@switch@iso(inc.x,switch.x)@inc.adj()
@cache
def insertion(x,y,z,t,i,j,k,l):
 a,b,c=x[i],y[j],z[k]
 p,q=coef(j,k,l),coef(i,l,t)
 yz=star(y,z)
 inc=ins(x,yz,i,l,t)@ten(ten(Id(a),ins(y,z,j,k,l)),Id(q))
 return inc@iso(T(T(T(a,b),c),T(p,q)),inc.x)
@cache
def pre(x,y,z):
 # Store immutable outer maps once so assembly only tensors the local slot.
 left=star(star(x,y),z);right=star(x,star(y,z)); data=[]
 for t in grades:
  for i,j,k in product(grades,repeat=3):
   if not x[i] or not y[j] or not z[k]:continue
   insrc=inter(i,j,k,t,True);outs=inter(i,j,k,t,False)
   for l,n in product(insrc,outs):
    ci=extraction(x,y,z,t,i,j,k,l);co=insertion(x,y,z,t,i,j,k,n)
    xyz=T(T(x[i],y[j]),z[k])
    p=ci.y[2];q=co.x[2]
    pmap=embed(pure(t),insrc.index(l)) if i*j*k else None
    qmap=embed(pure(t),outs.index(n)) if i*j*k else None
    data.append((t,Id(xyz),ci,co,p,q,pmap,qmap))
 return left,right,data
def alpha(x,y,z,index):
 left,right,data=pre(x,y,z);parts=[[],[]]
 for t,X,ci,co,p,q,pmap,qmap in data:
  if pmap is None:
   if index:continue
   f=iso(p,q)
  else:
   if not index:continue
   T0,lab,u,v=variables[index-1]
   if T0!=t:continue
   f=qmap.adj()@mat(pure(t),pure(t),[(lab,v,u,1)])@pmap
   if not any(m.nnz for m in f.m.values()):continue
  parts[t].append(co@ten(X,f)@ci)
 return tuple(stack(s,r,a) if s else None for s,r,a in zip(left,right,parts))
def edges(index):
 qq=star(Q,Q); a=alpha(Q,Q,Q,index);i=cid(Q)
 return (ten_to(a,i),alpha(Q,qq,Q,index),ten_to(i,a),
         alpha(qq,Q,Q,index),alpha(Q,Q,qq,index))
def compile_edges():
    # Each scalar is a sixteenth root times (1/sqrt(2))^length.
    # All arithmetic above is performed in the cyclotomic ring before lookup.
    codes={times(root(k),v):(k,l) for k in range(16)
           for l,v in enumerate((ONE,INVSQRT2,times(INVSQRT2,INVSQRT2)))}
    result=defaultdict(list)
    for c in range(1+len(variables)):
        for j,edge in enumerate(edges(c)):
            for t,f in enumerate(edge):
                if f is None:continue
                for label,matr in sorted(f.m.items()):
                    dim=len(bas(f.x)[label])
                    assert dim==len(bas(f.y)[label])
                    key=(j,t,label[0],label[1],dim)
                    for (r,s),v in sorted(matr.entries.items()):
                        phase,power=codes[v]
                        result[key].append((r*dim+s,c,phase,power))
    assert len(result)==30
    return {("e%d_%d%d%d_%d"%key):v for key,v in sorted(result.items())}

if __name__=='__main__':
    data=compile_edges()
    with gzip.open(sys.argv[1],'wt',encoding='ascii') as out:
        json.dump(data,out,separators=(',',':'),sort_keys=True)
    print('Computed',sum(len(v) for v in data.values()),'nonzero edge coefficients in characteristic zero.')
