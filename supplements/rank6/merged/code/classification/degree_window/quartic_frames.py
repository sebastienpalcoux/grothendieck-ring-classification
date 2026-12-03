import sys
from pathlib import Path
from paths import HERE,cache_file
import sympy as s
from fractions import Fraction as F
from sympy.polys.numberfields import field_isomorphism,round_two
from itertools import product,combinations_with_replacement
from math import isqrt
from collections import defaultdict
from verify_quadratic_lowmass import groups,sphere
x=s.Symbol('x')
def dot(a,b):return sum(i*j for i,j in zip(a,b))
def diag(v,Q):return dot(v,[dot(r,v) for r in Q])
def reduce_pair(H):
 n=H.rows;T=s.eye(n)
 while True:
    changed=False
    for i in range(n):
     for j in range(n):
        if i==j:continue
        Q=T*H*T.T
        k=round(Q[i,j]/Q[j,j])
        if k and Q[i,i]-2*k*Q[i,j]+k*k*Q[j,j]<Q[i,i]:
            T[i,:]-=k*T[j,:];changed=True
    if not changed:return T
def run(poly,f,g,profile,phase=0):
 m,b,c,n=poly
 cyclic=f in ("cyclic","cyclic5")
 if cyclic:
    if f=="cyclic5":
        quadterm,normterm=5*g,5*g*g
    else:
        quadterm,normterm=4*g,2*g*g
    fpoly=x**4-quadterm*x*x+normterm
    U=s.Matrix([[0,0,0,-normterm],[1,0,0,0],[0,1,0,quadterm],[0,0,1,0]])
    if f=="cyclic5":
        G=(2*U*U-5*g*s.eye(4))*U.inv()
    else:
        G=(U*U-2*g*s.eye(4))*U.inv()
    gs=[U,-U,G,-G]
    order,disc=round_two(s.Poly(fpoly,x));integ=order.matrix.to_Matrix()/order.denom
 else:
    fpoly=(x*x-f-g)**2-4*f*g
    U=s.Matrix([[0,0,0,-(f-g)**2],[1,0,0,0],[0,1,0,2*(f+g)],[0,0,1,0]])
    gs=[U,-U,(f-g)*U.inv(),(g-f)*U.inv()]
 I=s.eye(4)
 z=s.CRootOf(fpoly,3)
 coeff=field_isomorphism(s.CRootOf(x**4-m*x**3+b*x**2-c*x+n,3),z)[::-1]
 def elem(v,t=U):return sum((c*t**j for j,c in enumerate(v)),s.zeros(4))
 ds=[elem(coeff,t) for t in gs]
 ps=[d.inv() for d in ds]
 if not cyclic:
    from sympy.matrices.normalforms import hermite_normal_form
    sqrtf=(U+(f-g)*U.inv())/2;sqrtg=U-sqrtf
    raw=[I,sqrtf,sqrtg,sqrtf*sqrtg]
    lattice=4*I
    for v in product(range(4),repeat=4):
        e=sum((k*z for k,z in zip(v,raw)),s.zeros(4))/4
        if all(y.is_Integer for y in e.charpoly().all_coeffs()):
            lattice=lattice.row_join(s.Matrix(v))
    lattice=hermite_normal_form(lattice)
    integ=s.Matrix.hstack(*(Y[:,0] for Y in raw))*lattice/4
    disc=s.Matrix(4,4,lambda i,j:(elem(integ[:,i])*elem(integ[:,j])).trace()).det()
 base=[elem(integ[:,i]) for i in range(4)]
 G=s.Matrix(4,4,lambda i,j:(ps[0]*base[i]*base[j]).trace());H=G.inv()
 print('m',m,'integer basis disc',disc,'D',coeff,'H integral',all(z.is_Integer for z in H),flush=True)
 if any(not z.is_Integer for z in H):return []
 T=reduce_pair(H);A=T*H*T.T; B=integ*T.inv();print('H',A.tolist(),'B',B.tolist(),flush=True)
 base=[elem(B[:,j]) for j in range(4)]
 L=s.Matrix(3,4,lambda i,j:((ps[i+1]-ps[0])*base[j]).trace())
 q=A.inv(); Q=s.ilcm(*(v.q for v in q)); qq=(Q*q).tolist();h=s.ilcm(*(v.q for v in L));ll=(h*L).tolist()
 # Write arbitrary algebraic dimension in the fixed field, and check its exact signs.
 it=s.Poly(fpoly,x).intervals(eps=s.Rational(1,10**14))
 def dom(v):
    coeffB=list(B*s.Matrix(v))
    def bounds(i):
        a,b=it[i][0]
        if a==b:raise ValueError()
        lower=upper=0
        for j,c in enumerate(coeffB):
            A,Bb=c*a**j,c*b**j;lower+=min(A,Bb);upper+=max(A,Bb)
        return lower,upper
    al,ah=bounds(3)
    if ah<1:return False
    return all(max(-bounds(i)[1],bounds(i)[0])<=ah for i in range(3))
 cols=[]
 for v in product(*(range(-isqrt(A[i,i]),1+isqrt(A[i,i])) for i in range(4))):
    llv=[dot(k,v) for k in ll]
    w=diag(v,qq)
    if not 0<w<=Q or (w*(4 if profile=='44' else 20))%Q:continue
    if profile=='44' and any(y<0 or y%h for y in llv):continue
    if dom(v):cols.append(v)
 print('cols',len(cols),flush=True)
 u=tuple(B.inv()[:,0]);ii=list(combinations_with_replacement(range(4),2));target=tuple(A[i,j]-u[i]*u[j] for i,j in ii)
 tab=[tuple(v[i]*v[j] for i,j in ii) for v in cols]
 ix=range(len(cols)); pairs=defaultdict(list)
 for i,j in combinations_with_replacement(ix,2):pairs[tuple(x+y for x,y in zip(tab[i],tab[j]))].append((i,j))
 frames=[]
 for i,j,k in combinations_with_replacement(ix,3):
    rem=tuple(a-b-c-d for a,b,c,d in zip(target,tab[i],tab[j],tab[k]))
    for l,r in pairs.get(rem,()):
        if k<=l:frames.append([u]+[cols[d] for d in (i,j,k,l,r)])
 print('frames',len(frames),flush=True)
 used=0;rings=[]
 for vs in frames:
    if profile=='44':choices=[(aa,bb,d) for d,aa,bb in groups(4,2)]
    else:
        choices=[((1,)+a,(0,)+b,5) for a in sphere(1,5) for b in sphere(2,5) if dot(a,b)==0]
    choices=[(a,b,d) for a,b,d in choices if all(dot(a,c)==dot(b,c)==0 for c in zip(*vs))]
    if not choices:continue
    vals=[elem(B*s.Matrix(v)) for v in vs]
    ck=range(6);pcs={(i,j,k):(ps[0]*vals[i]*vals[j]*vals[k]).trace() for i,j,k in product(ck,repeat=3)}
    for a,b,d in choices:
        used+=1;ten=[]
        for (i,j,k),v in pcs.items():
            if profile=='44':
                vv=a[i]*a[j]*a[k]+d*b[i]*b[j]*a[k]+abs(d)*(b[i]*a[j]+a[i]*b[j])*b[k]
                v+=s.Rational(vv,16)
            else:
                # K'=Q(phi), f=4+2phi; Tr((a+b phi)^3/f).
                num=a[i]*a[j]*a[k];num1=a[i]*a[j]*b[k]+a[i]*b[j]*a[k]+b[i]*a[j]*a[k]
                num2=a[i]*b[j]*b[k]+b[i]*a[j]*b[k]+b[i]*b[j]*a[k];num3=b[i]*b[j]*b[k]
                phi=s.Matrix([[0,1],[1,1]]);iden=s.eye(2)
                v+=((4*iden+2*phi).inv()*(num*iden+num1*phi+num2*phi**2+num3*phi**3)).trace()
            if not v.is_Integer or v<0:break
            ten.append(int(v))
        if len(ten)==216:rings.append((vs,a,b,d,max(ten),ten))
 print('char completions',used,'rings',[(r[3],r[4]) for r in rings],flush=True)
 return rings
def all_frames():
    import pickle
    rows=[
      ((7392,145152,903168,1806336),3,14,'44',2),
      ((9360,171360,1036800,2073600),2,5,'55',0),
      ((10880,250880,1638400,3276800),'cyclic',5,'44',2),
      ((34500,711000,4500000,9000000),3,5,'55',2),
      ((48960,2269440,16588800,33177600),2,5,'44',6),
      ((63104,1453568,9469952,18939904),2,17,'44',6),
      ((69600,1670400,11520000,23040000),2,3,'44',4)]
    for polynomial,f,g,profile,count in rows:
        fr=run(polynomial,f,g,profile)
        assert len(fr)==count
        with open(cache_file(f'qt{polynomial[0]}_rings.pkl'),'wb') as fp:
            pickle.dump(fr,fp)
if __name__=='__main__': all_frames()
