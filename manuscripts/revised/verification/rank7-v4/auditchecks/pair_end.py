"""Independent completion of the static frames in Section 15.
Start at the dimension rows cross-checked by pair_sweep. Each column orbit is
computed twice for comparison. This file uses the fundamental discriminant
even at even d, and determines the remaining direction by orthogonal projection.
"""
from itertools import product,combinations,combinations_with_replacement,permutations
from math import lcm,gcd,isqrt,prod
from functools import cache
from fractions import Fraction as Q
from collections import Counter
from pathlib import Path
import sys,json
if not __debug__: raise RuntimeError("Enable assertions")
sys.path.insert(0,str(Path(__file__).resolve().parent))
import pair_sweep as sweep
target=sweep.target
num=Counter()
I=range(7)
TRI=list(combinations_with_replacement(range(1,7),3))
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def primitive(v):
    D=lcm(*(Q(x).denominator for x in v))
    z=tuple(int(x*D) for x in v)
    g=gcd(*z)
    assert g
    return tuple(w//g for w in z)
def rows():
    for F,fs,fac,m,k,e,M,s in sweep.records():
        nn=list(target.mixed_heights(F,fs,m,k,e,M,s))
        if nn or 1/s in sweep.LOW:
            for n,t,h,v in target.rows(F,fs,fac,m,k,s,nn,Counter()):
                yield F.c,fs,fac,m,k,e,M,s,n,t,h,v
def det(rows):
    if not rows:return 1
    if len(rows)==1:return rows[0][0]
    return sum((-1)**i*q*det([s[:i]+s[i+1:] for s in rows[1:]]) for i,q in enumerate(rows[0]) if q)
@cache
def sphere(A,f,first):
    # Enumerate every integer point; choose independent columns by determinant.
    n=len(A)
    out=set()
    if f<first*first: return ()
    for piv in combinations(range(1,7),n):
        C=[tuple(a[t] for a in A) for t in piv]
        d=det(C)
        if d:break
    else:raise AssertionError(A)
    free=[t for t in I if t not in piv]
    w=[]
    for j in range(n):
        w.append(tuple(-det(C[:j]+[tuple(a[t] for a in A)]+C[j+1:]) for t in free))
    def visit(k,u,R):
        if k<len(free):
            s=isqrt(R)
            for x in range(-s,s+1):visit(k+1,u+(x,),R-x*x)
            return
        t=[0]*7
        for j,x in zip(free,u):t[j]=x
        for j,c in zip(piv,w):
            b,r=divmod(dot(c,u),d)
            if r:return
            t[j]=b
            R-=b*b
            if R<0:return
        if not R:
            assert all(dot(t,r)==0 for r in A)
            out.add(tuple(t))
    visit(1,(first,),f-first*first)
    return tuple(sorted(out))

def canonical(A,fac):
    k=2
    for j,d,f in fac:
        if j==2:
            Y=k+1
            v=[tuple(sorted(zip(*a))) for a in
               (A,A[:Y]+(tuple(-x for x in A[Y]),)+A[Y+1:])]
            return min(v)
        k+=j
    return tuple(sorted(zip(*A)))
@cache
def frames(H,v,fac):
    out={}
    def build(A,t):
        if t==len(fac):
            key=canonical(A,fac)
            out[key]=A[2:]
            return
        j,d,f=fac[t]
        if j==1:
            for r in sphere(A,f,1): build(A+(r,),t+1)
        else:
            assert j==2
            if 2*f%abs(d):return
            for x in sphere(A,2*f,2):
                for y in sphere(A+(x,),2*f//abs(d),0):
                    if all((a-d*b)%2==0 for a,b in zip(x,y)):
                        build(A+(x,y),t+1)
    build((H,v),0)
    return out
def getframes(fac,h,v):
    H=primitive(h)
    ours=frames(H,v,fac)
    sp=target.specof(fac)
    reported=set()
    for fr in target.partial(sp,h,v):
        A=(H,v)
        for X,(_,d,_) in zip(fr,fac):
            if len(X)==1:A+=X
            elif d%4==1:A+=X
            else:
                x,y=X
                A+=(tuple(2*z for z in x),y)
        reported.add(canonical(A,fac))
    assert set(ours)==reported,(fac,h,v,len(ours),len(reported))
    yield from ours.values()
def direction(fac,h,v,s,z,U):
    D=dot(v,v)
    even=[h,v]
    odd=[]
    r=0
    for j,d,f in fac:
        even.append(U[r])
        if j==2:(odd if d<0 else even).append(U[r+1])
        r+=j
    basis=even+odd
    def G(i,l):
        return int(i==l)-sum(Q(row[i]*row[l],dot(row,row)) for row in basis)
    assert G(0,0)==z
    a=tuple(G(0,i)/z for i in I)
    for i in range(1,7):
        if G(i,i)!=z*a[i]*a[i]:
            u=primitive([G(i,l)-z*a[i]*a[l] for l in I])
            break
    assert not u[0] and z*dot(a,a)==1 and not dot(a,u)
    assert all(dot(u,t)==0 and dot(a,t)==0 for t in basis)
    even+=[a,u]
    cols=[tuple(t[i] for t in even+odd) for i in I]
    assert len(set(cols))==7
    try:dual=tuple(cols.index(tuple(t[i] for t in even)+tuple(-t[i] for t in odd)) for i in I)
    except ValueError:return
    assert dual[0]==0
    return a,u,dual
class Ring:
    # Arithmetic in Q[X]/(X^2-d), also used in a split algebra at the
    # formal height zero for a disjoint-support family.
    def __init__(self,d):
        self.d=d
    def norm(self,A):return A[0]**2-self.d*A[1]**2
    def mul(self,A,B):
        x,y=A
        u,v=B
        return x*u+self.d*y*v,x*v+y*u
    def inv(self,A):
        N=self.norm(A)
        return Q(A[0],N),Q(-A[1],N)
    def unit(self,V):
        return tuple(sum(self.mul(e,e)[j] for e in V) for j in (0,1))
    def layer(self,V,f=None):
        if f is None:f=self.unit(V)
        B=self.inv(f)
        weights=[self.mul(t,B) for t in V]
        out={}
        for i,j,k in TRI:
            out[i,j,k]=2*self.mul(self.mul(V[i],V[j]),weights[k])[0]
        return weights,out
def rroot(a):
    a=Q(a)
    r=Q(isqrt(a.numerator),isqrt(a.denominator))
    assert r*r==a
    return r
def layer(c,v,h,s,t):
    B=dot(v,v)
    l2=Q(1,s*B)
    if t is None:
        d=l2
        t=0
        b=1
    else:
        d=c
        b=rroot((Q(t*t,4)+l2)/d)
    A=Ring(d)
    cols=[(x+Q(t*y,2),b*y) for x,y in zip(h,v)]
    assert all(Q(A.norm(r)).denominator==1 or d!=c for r in cols)
    w,L=A.layer(cols)
    assert 2*w[0][0]==s and w[0][1]*(t or 0)<=0
    return w,L
def combine(fac,h,v,t,s,a,u,w,z,U,c):
    p,A=layer(c,v,h,s,t)
    q,B=layer(c,u,a,z,w)
    tau=Counter(A)
    tau.update(B)
    r=0
    rows=[]
    for j,d,f in fac:
        x=U[r]
        if j==2:
            y=U[r+1]
            f1=[(Q(i,2),Q(l,2)) for i,l in zip(x,y)]
            W,O=Ring(d).layer(f1,(f,0))
            tau.update(O)
            rows.append((j,f,x,y))
        else:
            for i,l,k in TRI:
                tau[i,l,k]+=Q(x[i]*x[l]*x[k],f)
            rows.append((j,f,x,(0,)*7))
        r+=j
    var=[]
    for key,b in tau.items():
        coef=prod(v[i] for i in key) if t is None else 0
        if not coef:
            if b%1 or b<0:return
        else:var.append((coef,b))
    if var:
        # theta mod 1 is obtained by solving the shortest scalar equation,
        # independently of the Bezout tensor used by common.py.
        h0,c0=min(var)
        theta=[Q(i-c0,h0) for i in range(h0)
               if all((b+Q(i-c0,h0)*k)%1==0 for k,b in var)]
        if not theta:return
        assert len(theta)==1
    return p,q,tau,rows
def signs(dual,V,H,static,tau,free):
    for sg in product(*[(0,) if dual[i]!=i else ((1,) if not i or (V[i]==0 and H[i]==1) else (1,-1)) for i in I]):
        if any(f%2 and (dot(sg,x)!=j or dot(sg,y)) for j,f,x,y in static):continue
        if any(sg[i]<0 and (not free or not V[i]*V[l]) and
               tau[tuple(sorted((i,l,dual[l])))]%2!=0 for i,l in product(range(1,7),repeat=2)):continue
        yield sg
def modes(c,m,p,q,static,nu,s,V,free):
    def pair(U):return [sum(x[j]*y for x,y in zip(U,nu)) for j in (0,1)]
    a,b=pair(p)
    x,y=pair(q)
    if 4*(a*a+x*x)+sum(Q(2*dot(nu,l)**2,j*f*f) for j,f,l,_ in static)>1:return False
    if c%2:
        sign=-1 if c%8==1 else 1
        modes=((0,1,1),(2,sign,2),(4,sign,3))
    else:modes=((2,-1,2),(2,1,2))
    for i,h,r in modes:
        cap=Q(r*r,c)-4*c*(i*q[0][1]+h*y)**2
        if cap<0:return False
        if not free:
            if 4*c*(i*p[0][1]+h*b)**2>cap:return False
        else:
            T=sweep.TC(c,m+1)[0]
            R=(i*s+2*h*a)**2*Q(T-2,T+2)
            S=Q(4*s*dot(nu,V)**2,dot(V,V)*(T+2))
            if R>S+cap and (R-S-cap)**2>4*S*cap:return False
    return True
def verify_hecke(tau,dual,h,v,t,c):
    baseline=json.loads((sweep.BASE/'baseline'/'realized_rings.json').read_text())
    r,=[r for r in baseline['rings'] if r['number']==30]
    assert r['id']=='HeckeDual'
    def N(i,j,k):
        if not i:return int(j==k)
        if not j:return int(i==k)
        if not k:return int(i==dual[j])
        return tau[tuple(sorted((i,j,dual[k])))]
    for perm in permutations(range(1,7)):
        u=(0,)+perm
        if all(N(i,j,k)==r['N'][u[i]][u[j]][u[k]] for i,j,k in product(I,repeat=3)):
            print('All 343 ordered products agree under',u)
            return
    raise AssertionError('No Hecke permutation')
def run(source,wide=False):
    num.clear()
    for c,fs,fac,m,k,e,M,s,n,t,h,v in source:
        T,C,B=sweep.TC(c,m)
        z=Q(C,k)
        num['rows']+=1
        for U in getframes(fac,h,v):
            num['partial']+=1
            q=direction(fac,h,v,s,z,U)
            if q is None:continue
            a,u,dual=q
            l2=Q(T+2,z*c*dot(u,u))
            if not sweep.issquare(l2.numerator*l2.denominator):continue
            w2=Q(T-2,z*dot(u,u))
            if not sweep.issquare(w2.numerator*w2.denominator):continue
            tp=Q(isqrt(w2.numerator*w2.denominator),w2.denominator)
            for w in (tp,-tp):
                if any((2*x+y*w)%1 or (x*x+x*y*w-Q(y*y,z*dot(u,u)))%1 for x,y in zip(a,u)):continue
                num['completed']+=1
                z0=combine(fac,h,v,t,s,a,u,w,z,U,c)
                if z0 is None:continue
                p,q0,tau,static=z0
                num['products']+=1
                free=n is None
                for nu in signs(dual,v,h,static,tau,free):
                    num['parity']+=1
                    if not modes(c,m,p,q0,static,nu,s,v,free):continue
                    num['mode']+=1
                    if fs==(4,4,4):
                        A=[i for i in I if v[i]==0 and h[i]==1]
                        assert len(A)==4
                        for i in A[1:]:
                            for j in set(I)-set(A):
                                assert tau[tuple(sorted((i,j,dual[j])))]==1
                        if any(dual[i]!=i for i in A):
                            num['cyclic']+=1
                        else:
                            assert all(all(not r[i] for i in set(I)-set(A)) for r in U)
                            if wide and any(dot(nu,r)!=0 for r in U):
                                num['four values']+=1
                                continue
                            QD=2*sum(x[0]*y for x,y in zip(p,nu))
                            if wide and 2*QD>=max(4*s,12*s*s+6*z*z+Q(3,4)-2*s):
                                # u has order 3 modulo two (T_1=3). H never
                                # reduces to 1 on W. D does or does not join H.
                                # The total mass away from 1 must be 2-integral.
                                assert (c,m,k,n,s,z,QD)==(5,1,8,None,Q(1,8),Q(1,8),Q(3,4))
                                assert all(w.denominator%2==0 for w in (z,z+s))
                                num['W mod 2']+=1
                                continue
                            assert 2*QD<max(4*s,12*s*s+6*z*z+Q(3,4)-2*s)
                            num['Klein']+=1
                        continue
                    if c==5 and fs==(4,5,5):
                        assert dot(nu,U[0])!=0
                        num['five']+=1
                        continue
                    assert (c,fs,m,k,n,s*t)==(5,(4,5,20),2,15,6,Q(4,3))
                    verify_hecke(tau,dual,h,v,t,c)
                    num['survive']+=1
    print('Independent §15 end',dict(num))
    if wide:return num
    assert num=={'rows':745,'partial':297,'completed':369,'products':54,
                 'parity':294,'mode':56,'Klein':12,'cyclic':41,'survive':1,'five':2}
if __name__=='__main__':run(rows())
