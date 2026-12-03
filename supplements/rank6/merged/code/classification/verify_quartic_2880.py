"""Exact dimension and fusion tensors for the cyclic quartic packet of trace 2880."""
from itertools import product,combinations_with_replacement
from math import isqrt
from functools import cache
import sympy as s
from sympy.polys.numberfields.basis import round_two
from verify_quadratic_lowmass import groups
def dot(a,b):return sum(x*y for x,y in zip(a,b))
P=(2880,134400,1024000,2048000)
T=s.Matrix([[0,0,0,-20],[1,0,0,0],[0,1,0,10],[0,0,1,0]])
I=s.eye(4)
def poly(A,*coef):return sum((c*A**i for i,c in enumerate(coef)),s.zeros(4))
D=poly(T,-880,-320,320,116);p=D.inv();gpoly=s.Symbol('x')
assert D.charpoly().all_coeffs()==[1,-2880,134400,-1024000,2048000]
O,disc=round_two(s.Poly(gpoly**4-10*gpoly**2+20,gpoly));
assert disc==8000
B=O.matrix.to_Matrix()/O.denom
basis=[poly(T,*col) for col in B.T.tolist()]
G=s.Matrix(4,4,lambda i,j:s.trace(p*basis[i]*basis[j]));H=G.inv()
Q=s.eye(4)
for loop in range(400):
 temp=Q*H*Q.T
 gain,i,j,v=min((k*k*temp[j,j]-2*k*temp[i,j],i,j,k) for i,j in product(range(4),repeat=2) if i!=j for k in (int(round(temp[i,j]/temp[j,j])),))
 if gain>=0:break
 Q[i,:]-=v*Q[j,:]
basis=[poly(T,*col) for col in (B*Q.inv()).T.tolist()]; G=s.Matrix(4,4,lambda i,j:s.trace(p*basis[i]*basis[j]));H=G.inv()
assert all(z.q==1 for z in H)
images=[2*(T*T-5*I)*T.inv(),-T,-2*(T*T-5*I)*T.inv()]
pp=[poly(z,-880,-320,320,116).inv() for z in images]
L=s.Matrix(3,4,lambda i,j:s.trace((pp[i]-p)*basis[j]))
coords=[Q[i,0] for i in range(4)]
assert H == 4*I and coords==[1,0,1,0]
bounds=[isqrt(int(H[i,i])) for i in range(4)]
# t = 2.689994... compute tight rational enclosure from the defining polynomial.
intervals=s.Poly(gpoly**4-10*gpoly**2+20,gpoly).intervals(eps=s.Rational(1,10**12))
rt0,rt1=intervals[-1][0]
def sign(A):
 v=A[:,0]
 if list(v)==[0]*4:return 0
 lo=sum(min(x*rt0**j,x*rt1**j) for j,x in enumerate(v))
 hi=sum(max(x*rt0**j,x*rt1**j) for j,x in enumerate(v))
 assert lo>0 or hi<0
 return 1 if lo>0 else -1
def dim(v):return sum((x*y for x,y in zip(v,basis)),s.zeros(4))
def mult_sub(A,h):return poly(h,*A[:,0])
den=s.ilcm(*(z.q for z in G));GG=[[int(den*z) for z in row] for row in G.tolist()];dl=s.ilcm(*(z.q for z in L));LL=[[int(dl*z) for z in row] for row in L.tolist()]
def generate():
 cols=[]
 for v in product(*(range(-b,b+1) for b in bounds)):
  diag=dot(v,[dot(w,v) for w in GG]);ls=[dot(w,v) for w in LL]
  if diag<=0 or diag>den or (4*diag)%den or any(z<0 or z%dl for z in ls):continue
  A=dim(v)
  if sign(A-I)<0 or any(sign(A+e*mult_sub(A,h))<0 for e in (-1,1) for h in images):continue
  cols.append(v)
 return cols
def frames(cols):
 H0=H-s.Matrix(coords)*s.Matrix(coords).T
 ij=list(combinations_with_replacement(range(4),2))
 sym=lambda v:tuple(v[i]*v[j] for i,j in ij)
 target=tuple(H0[i,j] for i,j in ij)
 pairtab={}
 for v in combinations_with_replacement(cols,2):
  w=tuple(map(sum,zip(*(sym(r) for r in v))));pairtab.setdefault(w,[]).append(v)
 out=set()
 for v in combinations_with_replacement(cols,3):
  rest=tuple(a-sum(b) for a,b in zip(target,zip(*(sym(r) for r in v))))
  for ws in pairtab.get(rest,[]):out.add((tuple(coords),)+tuple(sorted(v+ws)))
 return sorted(out)
def complete(fr):
 ds=[dim(v) for v in fr];pcs={(i,j,k):s.trace(p*ds[i]*ds[j]*ds[k]) for i,j,k in product(range(6),repeat=3)}
 for d,a,b in groups(4,2):
  if any(dot(c,w) for c in (a,b) for w in zip(*fr)):continue
  ten=[]
  for (i,j,k),p0 in pcs.items():
   n=a[i]*a[j]*a[k]+d*b[i]*b[j]*a[k]+abs(d)*(b[i]*a[j]+a[i]*b[j])*b[k]
   z=p0+s.Rational(n,16)
   if z.q!=1 or z<0:break
   ten.append(int(z))
  if len(ten)==216:yield d,ten

def check():
    cols=generate()
    fs=frames(cols)
    assert len(cols)==8 and len(fs)==1
    fr=fs[0]
    assert [dim(fr[j]) for j in (0,1,2,5)]==[I,T*T-3*I,T*T-3*I,I]
    tables=list(complete(fr))
    assert sorted((d,max(tab)) for d,tab in tables)==[(-4,32),(1,32)]
    for _,table in tables:
        assert all(table[36*i+6*j+k]==0 for i,j in product((0,1,2,5),repeat=2) for k in (3,4))
    print("The trace-2880 spectrum has eight simple-dimension candidates, one frame and two based tensors. Both have the excluded rank-four subring.")

if __name__=='__main__':
    check()
