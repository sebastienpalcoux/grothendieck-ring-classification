from itertools import product,combinations_with_replacement
from math import gcd,isqrt,prod
from functools import cache
from fractions import Fraction as F
import sympy as s,numpy as np
from paths import data,cache_file
import pickle,json
zero=(0,0,0,0);one=(1,0,0,0)
def mul(x,y):
 a,b,c,d=x;A,B,C,D=y
 return (a*A+3*b*B+c*C+3*d*D,a*B+b*A+c*D+d*C,a*C+c*A+c*C+3*(b*D+d*B+d*D),a*D+b*C+c*B+d*A+c*D+d*C)
def add(x,y):return tuple(a+b for a,b in zip(x,y))
def scl(v,k):return tuple(t*k for t in v)
def con(x,i):
 a,b,c,d=x
 if i&1:b=-b;d=-d
 if i&2:a+=c;b+=d;c=-c;d=-d
 return a,b,c,d
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def ellipsoid(gram):
 # Project to successively larger coordinate subspaces, in the order giving earliest narrow bounds.
 order=(0,4,5,1,2,3);G=gram.extract(order,order);lits=[((),())]
 def rec(v,row):
    i=len(v)
    if i==6:
        return [tuple(v[order.index(j)] for j in range(6))]
    S,Delta=row[i];out=[]
    for w in range(1+(1 if i==0 else isqrt(G[i,i]))):
        t=v+(w,)
        if sum(t[j]*dot(t,S[j]) for j in range(i+1))<=Delta:out.extend(rec(t,row))
    return out
 gg=[]
 for k in range(1,7):
    g=G[:k,:k];gg.append(([[int(v) for v in r] for r in g.adjugate().tolist()],int(g.det())))
 return rec((),gg)
# p=48-21*phi-5*sqrt3*phi, divided by 300. K integral basis 1,r,phi,r*phi.
p=(48,0,-21,-5)
ds=(one,(19,11,30,18),(12,7,20,11),(12,7,20,11),one,(3,1,5,3))
def cols(fr):
 vs,a,b,dt,mu,ten=fr
 mats=np.array(ten).reshape(6,6,6);gram=s.Matrix(sum(v@v.T for v in mats));pts=ellipsoid(gram)
 print('ellipsoid',len(pts),flush=True)
 delta=set(con(p,j) for j in range(4))
 sv=(90,0,-30,0);delta.update((sv,con(sv,2)))
 dp=[mul(d,p) for d in ds]
 allgood=[]
 for x in pts:
    if not any(x):continue
    q=tuple(dot(x,c) for c in zip(*dp));tg=[con(q,i) for i in (1,2,3)]
    adj=mul(tg[0],mul(tg[1],tg[2]));n=mul(adj,q)[0]
    if any((300*w)%n for w in adj) or any(z%n for h in tg for z in mul(h,adj)):continue
    ax,bx=dot(a,x),dot(b,x);chi=(3*ax-bx,0,2*bx-ax,0)
    if any((30*z)%n for h in (chi,con(chi,2)) for z in mul(h,adj)):continue
    if x[0] and q not in delta:continue
    if x[0] and q in [con(p,i) for i in range(4)]:
        j=next(i for i in range(4) if q==con(p,i))
        exp=tuple(int(k==0)+(1 if j==0 else 0) for k in range(6))
        # direct F(A_g) via character inversion, with t=conj(p)-p and complements
        r=add(con(p,j),scl(p,-1));h=add(con(sv,j),scl(sv,-1))
        vv=[]
        for i,d in enumerate(ds):
            qtrace=sum(con(mul(d,r),k)[0] for k in range(4))
            t=mul((a[i],0,b[i],0),h);rr=t[0]+con(t,2)[0]
            assert (qtrace+rr)%300==0;vv.append(int(i==0)+(qtrace+rr)//300)
        if tuple(vv)!=x:continue
    allgood.append((x,q,chi))
 print('central restrictions',len(allgood),flush=True)
 return gram,allgood
def cyclo_trace():
 # Trace powers from Q(zeta360) to K; first form invariant sums in Q(zeta60), expressing cosets in basis K.
 from math import lcm
 from sympy import kronecker_symbol as kr
 X=s.Symbol('x')
 C=s.Poly(s.cyclotomic_poly(60,X),X)
 def root(k):return s.rem(s.Poly(X**(k%60),X),C).as_dict()
 def vec(z):return s.Matrix([z.get((i,),0) for i in range(C.degree())])
 I=vec(root(0));sr=vec(root(5))+vec(root(-5));ph=I+vec(root(12))+vec(root(-12))
 rph=sr+sum((vec(root(a+b)) for a,b in product((5,-5),(12,-12))),s.zeros(C.degree(),1))
 basis=s.Matrix.hstack(I,sr,ph,rph);L=(basis.T*basis).inv()*basis.T
 ker=[h for h in range(60) if gcd(h,60)==1 and kr(12,h)==kr(5,h)==1]
 assert len(ker)==4
 rv=[tuple(L*sum((vec(root(j*h)) for h in ker),s.zeros(C.degree(),1))) for j in range(60)]
 assert all(z.q==1 for v in rv for z in v);rv=[tuple(map(int,v)) for v in rv]
 return [rv[k//6] if k%6==0 else zero for k in range(360)]
r360=cyclo_trace();pairs=list(combinations_with_replacement(range(6),2))
def rays(fr):
 G,points=cols(fr);vs,a,b,dt,mu,ten=fr
 allcol=[];nd=0
 for x,q,chi in points:
    # nonzero sqrt15-coefficient gives theta^60=1 and, outside A_g, theta!=1.
    lim=1 if x[0] else 2 if x[4] else 60 if q[3] else 360
    idx=[k*(360//lim) for k in range(lim) if not any(chi) or ((k*(360//lim))%9==0)]
    tt={(r360[k],r360[2*k%360],r360[3*k%360]) for k in idx if x[0] or not(q[3] and k==0)}
    if not(x[0] or x[4] or q[3]):tt.add((zero,zero,zero))
    for t1,t2,t3 in tt:
        col=[1200*x[i]*x[j] for i,j in pairs]
        for tw in (t1,t2,t3):
            v=mul(q,tw);col.extend(k*z for k in x for z in v)
        for j in (1,2,3):
            v=mul(con(q,j),t1);col.extend(k*z for k in x for z in v)
        for j,h in ((0,chi),(2,con(chi,2))):
            v=add(scl(mul(h,t1),30),scl(one,-1200*int(x[0] and q==con((90,0,-30,0),j))))
            col.extend(k*z for k in x for z in v)
        allcol.append(col)
 print('columns',len(allcol),flush=True);return G,np.array(allcol,dtype=np.int64)
def solve(fr):
 G,A=rays(fr);tar=np.zeros(A.shape[1],dtype=np.int64)
 tar[:21]=[int(G[i,j])*1200 for i,j in pairs]
 tar[21]=1200;tar[45]=1200;tar[45+4*4]=1200
 tar[69]=1200
 # known third indicators of X5 and g are zero. Other traces rational but unknown.
 deps=[(0,25,16,17,0,4),(0,30,19,20,0,5),(0,13,8,8,0,2)]
 # order used by trace34500 (both, g, f) vs here (f,g,both).
 deps=[deps[2],deps[1],deps[0]]
 for j,d in enumerate(deps):
    for i,t in enumerate(d):tar[93+24*j+4*i]=(int(i==0)+t)*1200
 # determine separately short-row induction target already encoded.
 with open(data('v4_34500.json')) as fp:ray=json.load(fp)
 rr=np.zeros(A.shape[1],dtype=np.int64)
 for j,y in ray.items():rr[int(j)]=int(y)
 assert set(map(int,ray)).issubset(set(range(45))|{i for i in range(45,69) if (i-45)%4 or (i-45)//4 in (0,4)})
 assert max(int(abs(A).max()),int(abs(tar).max()))*sum(abs(int(a)) for a in rr)<2**62
 assert min(A@rr)>=0 and tar@rr<0
 print('Exact integer separator verified at trace 34500.')
if __name__=='__main__':
 frs=pickle.load(open(cache_file('qt34500_rings.pkl'),'rb'))
 # Swapping the two equal dimension objects 2,3 interchanges the two tables.
 perm=(0,1,3,2,4,5)
 r0=np.array(frs[0][-1]).reshape(6,6,6);r1=np.array(frs[1][-1]).reshape(6,6,6)
 assert np.array_equal(r0[np.ix_(perm,perm,perm)],r1)
 solve(frs[0])
