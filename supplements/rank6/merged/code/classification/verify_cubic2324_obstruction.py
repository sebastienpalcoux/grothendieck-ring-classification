"""Exclude both cubic trace-2324 tensors by the same exact integral separator."""
from itertools import combinations_with_replacement,product
from math import isqrt
import numpy as np
import sympy as sp
ONE=(1,0,0); ZERO=(0,0,0); T=(0,1,0); P=(5,-4,0)
def mul(x,y):
    a,b,c=x;d,e,f=y
    return (a*d+b*f+c*e-c*f,a*e+b*d+2*(b*f+c*e)-c*f,
            a*f+b*e+c*d-b*f-c*e+3*c*f)
def conj(x):
    a,b,c=x
    return a-2*b+3*c,-c,b-c
def trace(x):return 3*x[0]-x[1]+5*x[2]
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def add(x,y):return tuple(a+b for a,b in zip(x,y))
def scale(x,n):return tuple(a*n for a in x)
ds=[ONE,(2,8,4),(2,8,4),(1,4,2),(5,14,6),(5,10,4)]
a=np.array([1,-1,-1,3,1,-1],dtype=int)
b=np.array([0,1,-1,0,0,0],dtype=int)
h=np.array([1,0,0,-1,1,-1],dtype=int)
G=sp.Matrix(6,6,lambda i,j:trace(mul(ds[i],ds[j]))+2*a[i]*a[j]+14*b[i]*b[j]+h[i]*h[j])
det=int(G.det());adj=np.array(G.adjugate(),dtype=np.int64);caps=list(map(isqrt,G.diagonal()))
print('caps det',caps,det,flush=True)
def cols():
 middle=np.array(list(product(*(range(1+c)for c in caps[1:5]))))
 grid=np.zeros((len(middle),6),dtype=np.int64);grid[:,1:5]=middle
 assert max(abs(int(j))for j in adj.flat)*sum(caps)**2<2**63
 qs=[P,conj(P),conj(conj(P))];unitq=qs+[ONE,scale(ONE,7)]
 out=[]
 for u,v5 in product(range(2),range(1+caps[5])):
  grid[:,0]=u;grid[:,5]=v5
  subset=grid[np.sum((grid@adj)*grid,axis=1)<=det]
  for v in subset:
   x=tuple(map(int,v));q=mul(P,tuple(dot(x,c)for c in zip(*ds)));q1=conj(q);q2=conj(q1);aq=mul(q1,q2);n=mul(q,aq)[0]
   if not n or any(28*j%n for j in aq) or any(z%n for y in (q1,q2)for z in mul(y,aq)):continue
   A=int(a@v);B=int(b@v);H=int(h@v)
   if any(7*H*j%n for j in aq):continue
   if any(2*A*j%n for j in aq):continue
   if any(28*B*B*j%(n*n) for j in mul(aq,aq)):continue
   if u and q not in unitq:continue
   if u and q in qs:
    p0=[int(j==0)+sp.Rational(trace(mul(y,add(q,scale(P,-1)))),28)for j,y in enumerate(ds)]
    if list(x)!=p0:continue
   out.append((x,q,A,B,H))
 return out
def options(flag):
 cs=[(2,0,0),T]
 for i in range(2,8):cs.append(add(mul(T,cs[-1]),scale(cs[-2],-1)))
 assert cs[7]==cs[0]
 if flag=='unit':return [(cs[0],cs[0],cs[0])]
 if flag=='minus':return [(scale(cs[0],-1),cs[0],scale(cs[0],-1))]
 out={(scale(cs[j],(1,0,-1,0)[k]),scale(cs[2*j%7],(1,-1,1,-1)[k]),scale(cs[3*j%7],(1,0,-1,0)[k]))for j,k in product(range(7),range(4))}
 out.add((ZERO,ZERO,ZERO))
 return sorted(out)


RAY=[0, 0, 0, 0, 0, 0, 36633, 73085, 180104, 0, -113981, 36043, 178295, 0, -112357, 250286, 0, -197756, 121546, 0, 54642, 0, 0, 0, 304800, 924013, -29708, 328231, 1025485, 9881, 22913670, 28798326, 35400251, 0, 0, -1362282, 0, -910873, 0, 0, 0, 0, -131717, -588904, 58852, -123933, -622127, 44266, 13032661, 14240920, 17511118, 79894, 0, 351488, 1215599, 1357679, 1267591]

def verify():
    vectors=cols()
    assert len(vectors)==812
    pairs=list(combinations_with_replacement(range(6),2))
    vac=[next(x for x,q,*r in vectors if x[0] and q==p)
         for p in (P,conj(P),conj(conj(P)))]
    a4=(1,4,4,4,8,6);a28=(1,0,0,2,2,0)
    unit_options=[v for v in vectors if v[0][0]]
    # Symmetry H(F(A_{28}))/4=chi_28(F(A_4))/28.
    matches=[]
    for x,q,A,B,H in unit_options:
        if q!=(7,0,0):continue
        for y,s,C,D,J in unit_options:
            if s==ONE and 7*J==A and B==0:matches.append((x,y))
    assert matches==[(a4,a28)]
    lag=[*vac,a4,a28,a28]
    assert all(x[0]==1 for x in lag) and len(lag)==6
    assert list(map(lambda x:int(dot(h,x)),lag))==[1,1,1,-1,1,1]
    residual=np.array(G,dtype=int)-sum(np.outer(x,x)for x in lag)
    pts=[]
    for x,q,A,B,H in vectors:
        if x[0] or np.any(np.outer(x,x)>residual):continue
        for u,v in set((r[0],r[1]) for r in options('minus' if H else 'free')):
            row=[56*x[i]*x[j] for i,j in pairs]
            for w in (u,v):
                z=mul(q,w)
                row.extend(n*a for n in x for a in z)
            pts.append(dot(row,RAY))
    assert len(pts)==5322 and min(pts)==8
    target=[]
    for signs in product((-1,1),repeat=5):
        row=[56*int(residual[i,j]) for i,j in pairs]
        for sig in ((1,0,0,0,0,0),(1,)+signs):
            for i in range(6):
                z=scale(ONE,56*sig[i])
                for x in lag:
                    q=mul(P,tuple(dot(x,y) for y in zip(*ds)))
                    z=add(z,scale(q,-2*x[i]))
                row.extend(z)
        target.append(dot(row,RAY))
    assert len(target)==32 and max(target)==-999929896
    print('5322 columns with minimum 8 and 32 vertices with maximum -999929896.')

if __name__=='__main__':verify()
