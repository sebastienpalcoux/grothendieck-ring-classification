import sympy as s
from itertools import product, combinations_with_replacement
from math import isqrt
from collections import defaultdict
from sympy.polys.numberfields import field_isomorphism
from pathlib import Path
import sys
from paths import HERE
from verify_quadratic_lowmass import groups
x=s.Symbol('x');poly=(34992,1057536,2985984)
U=s.Matrix([[0,0,-1],[1,0,3],[0,1,0]])
Id=s.eye(3);z=s.CRootOf(x**3-3*x+1,2)
def M(a,t):return sum((c*t**i for i,c in enumerate(a)),s.zeros(3))
def reduction(H):
 T=s.eye(3)
 while True:
    changed=False
    for i in range(3):
     for j in range(3):
        if i==j:continue
        Q=T*H*T.T
        k=round(Q[i,j]/Q[j,j])
        if k and Q[i,i]-2*k*Q[i,j]+k*k*Q[j,j]<Q[i,i]:
            T[i,:]-=k*T[j,:];changed=True
    if not changed:break
 return T
def vdot(a,b):return sum(x*y for x,y in zip(a,b))
def field_value(v,B):return tuple(vdot(v,row) for row in B.tolist())
def cubic_run():
 m,b,n=poly
 c=field_isomorphism(s.CRootOf(x**3-m*x*x+b*x-n,2),z)[::-1]
 t=U;Ds=[]
 for j in range(3):Ds.append(M(c,t));t=t*t-2*Id
 p=Ds[0].inv(); bas=[Id,U,U*U]
 H=s.Matrix(3,3,lambda i,j:(bas[i]*bas[j]*p).trace()).inv()
 P=reduction(H);A=P*H*P.T; B=P.inv()
 print('D',c,'B',B.tolist(),'Gram',A.tolist(),flush=True)
 q=A.inv()
 ps=[(g.inv()-p) for g in Ds[1:]]
 bas=[M(B[:,i],U) for i in range(3)]
 gaps=[tuple((W*r).trace() for W in bas) for r in ps]
 # Rational interval about t=2cos(2pi/9)=1.532..., conjugate values at remaining two roots.
 rr=s.Poly(x**3-3*x+1,x).intervals(eps=s.Rational(1,10**14))
 def value(k,coeffs):
    v=(s.Rational(0),s.Rational(0));a,b=rr[k][0]
    for e,c in enumerate(coeffs):
        l=min(a**e,b**e);h=max(a**e,b**e)
        v=(v[0]+min(c*l,c*h),v[1]+max(c*l,c*h))
    return v
 u=tuple(P[:,0]);cols=[]
 for v in product(*(range(-isqrt(A[i,i]),isqrt(A[i,i])+1) for i in range(3))):
    L=(s.Matrix(1,3,v)*q*s.Matrix(v))[0]
    if not (0<L<=1 and (48*L).q==1):continue
    if any(not (y.is_Integer and y>=0) for y in (vdot(o,v) for o in gaps)):continue
    coords=field_value(v,B);a,b=value(2,coords)
    if b<1 or any(max(-value(i,coords)[1],value(i,coords)[0])>b for i in range(2)):continue
    cols.append(v)
 print('cols',len(cols),flush=True)
 inds=list(combinations_with_replacement(range(3),2))
 def outer(v):return tuple(v[i]*v[j] for i,j in inds)
 tab=[outer(v) for v in cols];target=tuple(A[i,j]-u[i]*u[j] for i,j in inds)
 ix=range(len(cols));pairs=defaultdict(list)
 for i,j in combinations_with_replacement(ix,2):pairs[tuple(x+y for x,y in zip(tab[i],tab[j]))].append((i,j))
 frames=[]
 for i,j,k in combinations_with_replacement(ix,3):
    rem=tuple(a-b-c-d for a,b,c,d in zip(target,tab[i],tab[j],tab[k]))
    for l,r in pairs.get(rem,()):
        if k<=l:frames.append([u]+[cols[d] for d in (i,j,k,l,r)])
 print('frames',len(frames),flush=True)
 profiles=[]
 for vs in frames:
    choices=[]
    for f in (3,4,16):
        choices.append([a for _,a,_ in groups(f,1) if all(vdot(a,t)==0 for t in zip(*vs))])
    rs=[r for r in product(*choices) if all(vdot(r[i],r[j])==0 for i,j in ((0,1),(1,2),(0,2)))]
    ds=[M(field_value(v,B),U) for v in vs]
    for rows in rs:
        good=True
        for i,j,k in combinations_with_replacement(range(6),3):
            val=(ds[i]*ds[j]*ds[k]*p).trace()+sum(s.Rational(r[i]*r[j]*r[k],f) for f,r in zip((3,4,16),rows))
            if val<0 or not val.is_Integer:good=False;break
        if good:profiles.append((vs,rows))
 assert (len(cols),len(frames),len(profiles)) == (27,1,0)
cubic_run()
