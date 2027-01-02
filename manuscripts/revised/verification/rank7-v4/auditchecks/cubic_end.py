"""Cubic terminal reconstruction, by enumerating rows in the integer nullspace.
The manuscript search enumerates individual columns. This check uses the
dual Gram matrix XX^t, reduces the row basis by integral congruence,
and compares every frame orbit and every tuple of three rows.
"""
from pathlib import Path
from collections import Counter
from fractions import Fraction as Q
from itertools import permutations,product,combinations,combinations_with_replacement
from math import isqrt,prod
from functools import cache
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from number import Field,solve
import one_frames as af
from one_frames import key,generate,flatten,dot
import cubic as ref
from groups import match
from inventory import catalogue
I=range(7)
def sq(x):return x>=0 and isqrt(x)**2==x
class K3(Field):
    def __init__(self,c):
        self.c=c
        m={7:-1,9:0,13:1,19:2}[c]
        super().__init__((1,-m,-m-3,-1))
        self.e=self.one,self.x,self.mul(self.x,self.x)
        self.y=self.scale(self.add(self.one,self.inv(self.x)),-1)
        assert all(v%1==0 for v in self.y)
        self.y=tuple(map(int,self.y))
        self.z=self.mul(self.y,self.y)
        self.weights=tuple(self.tr0(x) for x in self.e)
        self.phi=self.y
        if any((x-y)%2 for x,y in zip(self.y,self.e[-1])):self.phi=self.sig(self.y)
        assert all(not (x-y)%2 for x,y in zip(self.phi,self.e[-1]))
    def sig(self,v):
        a,b,c=v
        return tuple(a*x+b*y+c*z for x,y,z in zip(self.one,self.y,self.z))
    def tr0(self,v):return sum(row[i] for i,row in enumerate(self.matrix(v)))
    def tr(self,v):return dot(self.weights,v)
    def det(self,v):return self.mul(v,self.sig(v),self.sig(self.sig(v)))[0]
    def var(self,v):return (3*self.tr(self.mul(v,v))-self.tr(v)**2)//2
    @cache
    def dualgram(self,Z,L):
        G=[[self.tr(self.mul(Z,v,w)) for w in self.e] for v in self.e]
        H=[solve(G,self.scale(e,L)) for e in self.e]
        assert all(v%1==0 for r in H for v in r)
        return tuple(tuple(map(int,r)) for r in H)

def gram_reduce(G):
    # Choose the shortest possible row in each pair by shearing.
    k=len(G)
    T=[[int(i==j) for j in range(k)] for i in range(k)]
    B=[list(row) for row in G]
    while True:
        savings=[]
        for i,j in permutations(range(k),2):
            if not B[j][j]:continue
            q=(2*B[i][j]+B[j][j])//(2*B[j][j])
            savings.append((q*(2*B[i][j]-q*B[j][j]),i,j,q))
        h,i,j,q=max(savings)
        if h<=0:break
        T[i]=[a-q*b for a,b in zip(T[i],T[j])]
        B[i]=[a-q*b for a,b in zip(B[i],B[j])]
        for row in B:row[i]-=q*row[j]
    p=sorted(range(k),key=lambda j:(B[j][j],-j))
    T=[T[i] for i in p]
    B=[[B[i][j] for j in p] for i in p]
    W=[solve(list(zip(*T)),[int(i==j) for i in range(k)]) for j in range(k)]
    assert all(x%1==0 for r in W for x in r)
    return T,B,tuple(tuple(map(int,r)) for r in W)
def transform(P,X):
    return tuple(tuple(dot(u,v) for v in zip(*X)) for u in P)
def determinant(C):
    if not C:return 1
    if len(C)==1:return C[0][0]
    # Exact Bareiss elimination.
    U=[list(v) for v in C]
    c=sgn=1;n=len(C)
    for i in range(n-1):
        k=next((j for j in range(i,n) if U[j][i]),None)
        if k is None:return 0
        if k!=i:U[k],U[i]=U[i],U[k];sgn=-sgn
        d=U[i][i]
        for j in range(i+1,n):
            for h in range(i+1,n):U[j][h]=(U[j][h]*d-U[j][i]*U[i][h])//c
        c=d
    return sgn*U[-1][-1]
def sphere(A,v,n):
    # Free coordinates on the ellipsoid. Complete the square at the last one.
    m=len(v)
    C=[tuple(t) for t in zip(*A)]
    for h in combinations(I,m):
        U=[C[i] for i in h]
        d=determinant(U)
        if d:break
    else:raise ArithmeticError
    J=[j for j in I if j not in h]
    def solve0(b):return tuple(determinant(U[:i]+[b]+U[i+1:]) for i in range(m))
    u=solve0(v)
    B=[solve0(C[j]) for j in J]
    def finish(f,t):
        if any(x%d for x in t):return
        w=[0]*7
        for j,x in zip(h,t):w[j]=x//d
        for j,x in zip(J,f):w[j]=x
        assert dot(w,w)==n and [dot(a,w) for a in A]==list(v)
        yield tuple(w)
    def visit(k,T,t,F):
        if k==len(J)-1:
            a=d*d+dot(B[k],B[k])
            b=dot(t,B[k])
            disc=b*b-a*(dot(t,t)-T*d*d)
            if not sq(disc):return
            for y in {b+isqrt(disc),b-isqrt(disc)}:
                x,r=divmod(y,a)
                if r:continue
                yield from finish(F+(x,),tuple(u-x*w for u,w in zip(t,B[k])))
        elif k==len(J):
            if dot(t,t)==T*d*d:yield from finish(F,t)
        else:
            for x in range(-isqrt(T),isqrt(T)+1):
                yield from visit(k+1,T-x*x,tuple(a-x*b for a,b in zip(t,B[k])),F+(x,))
    yield from visit(0,n,u,())
def systems(G,first,extra):
    T,B,inv=gram_reduce(G)
    A=((1,0,0,0,0,0,0),)+tuple(extra)
    sides=[dot(t,first) for t in T]
    def visit(L):
        k=len(L)
        if k==len(G):
            X=transform(inv,L)
            assert all(dot(x,y)==G[i][j] for i,x in enumerate(X) for j,y in enumerate(X))
            assert [v[0] for v in X]==list(first)
            yield X
            return
        rhs=[sides[k]]+[0]*len(extra)+B[k][:k]
        seen=set()
        for w in sphere(A+L,rhs,B[k][k]):
            if not extra:
                # Quotient signed permutations only for the non-Perron frame.
                a=tuple(sorted(af.normkey(v) for v in list(zip(*(L+(w,))))[1:]))
                if a in seen:continue
                seen.add(a)
            yield from visit(L+(w,))
    yield from visit(())
def spec(fs,N):
    opts=[]
    for f,n in sorted(Counter(fs).items()):
        assert n<=3
        L=[((f,0),)*n]
        if n>=2:
            for d in range(-f,f+1):
                if d in (0,1) or any(d%(k*k)==0 for k in range(2,isqrt(abs(d))+1)):continue
                t=abs(af.fundamental(d))
                if t>f or 2*f%t or (d<0 and f%t):continue
                L.append(((f,d),)+((f,0),)*(n-2))
        if n==3:
            # No conductor of an abelian cubic orbit has square dividing f^3.
            assert f in (5,6,8)
        opts.append(L)
    for comb in product(*opts):
        sp=sum(comb,())
        neg=[(f,abs(af.fundamental(d))) for f,d in sp if d<0]
        if len(neg)==1 and not sq(neg[0][0]//neg[0][1]):continue
        if sq(N*prod(fs)*prod(abs(af.fundamental(d)) for f,d in sp if d)):yield sp
def visible(A):
    # Test the rank of the projection by solving its normal equations.
    # Simpler equivalent criterion on the orthogonalized rows in the rational case.
    B=[]
    for v in A:
        u=tuple(v)
        for w in B:u=tuple(a-Q(dot(u,w),dot(w,w))*b for a,b in zip(u,w))
        B.append(u)
    return all(sum(Q(w[j]**2,dot(w,w)) for w in B)<1 for j in I)
@cache
def double_rows(H,F):
    G=[list(v)+[0] for v in H]+[[0,0,0,F]]
    return {key(((F,0),)*4,A) for A in systems(G,(1,0,0,1),()) if visible(A)}
def frame_sets(K,Z,L,fs,sec):
    if sec:
        W,M=sec
        F,=fs
        return {((F,0),):double_rows(K.dualgram(W,M),F)}
    d={}
    for sp in spec(fs,L**3//K.det(Z)):
        A={k for k,t in generate(sp).items() if visible(t)}
        if A:d[sp]=A
    return d


def signs(K,L,Z,A,sp,sec,x,st):
    # Compute the ordered coefficients N_ij^k using complex conjugation on k.
    H=K.scale(K.inv(Z),L)
    assert K.mul(H,Z)==K.const(L) and K.integral(H)
    norms=all(not (K.det(H)%abs(K.det(r))) for r in x)
    divides=all(K.integral(K.mul(H,K.inv(r))) for r in x)
    assert not divides or norms
    if norms:st['norm']+=1
    if divides:st['divides']+=1
    if L==2366:
        r=(10896,-2691,-4849)
        assert K.det(r)==1763 and any(r in {v,K.scale(v,-1)} for v in x)
        assert K.det(H)==2366**3 and K.det(H)%1763==732 and not norms
    def matmul(U,V):
        return tuple(tuple(dot(a,b) for b in zip(*V)) for a in U)
    static=[]
    if sec:
        W,M=sec
        static.append((W,M,tuple(zip(*A[:3]))))
    static.append((Z,L,x))
    rows=A[3:] if sec else A
    assert len(rows)==sum(1+bool(d) for g,d in sp)
    # Inversion at all 343 entries. Fail on a first nonintegral value.
    def calculate(i,j):
        acc=[0]*7
        for W,M,V in static:
            a=K.mul(W,V[i],V[j])
            t=tuple(K.tr(K.mul(a,b)) for b in K.e)
            for k in I:acc[k]+=Q(dot(t,V[k]),M)
        it=iter(rows)
        for g,d in sp:
            u=next(it)
            if not d:
                for k in I:acc[k]+=Q(u[i]*u[j]*u[k],g)
                continue
            D=af.fundamental(d)
            v=next(it)
            real=u[i]*u[j]+D*v[i]*v[j]
            im=u[i]*v[j]+u[j]*v[i]
            for k in I:acc[k]+=Q(real*u[k]+abs(D)*im*v[k],4*g)
        return tuple(acc)
    N=[]
    for i in I:
        B=[]
        for j in I:
            r=calculate(i,j)
            if any(t%1 for t in r):return
            B.append(tuple(map(int,r)))
        N.append(tuple(B))
    st['all integral']+=1
    if divides:st['integral']+=1
    assert all(N[0][i][j]==(i==j) for i,j in product(I,repeat=2))
    assert all(N[i][j]==N[j][i] and matmul(N[i],N[j])==matmul(N[j],N[i])
               for i,j in combinations(I,2))
    # Nonzero entries supply linear equations in the signs, over F_2.
    eqs=set((1<<i ^ 1<<j ^ 1<<k, N[i][j][k]<0)
            for i,j,k in product(I,repeat=3) if N[i][j][k])
    for m in range(0,128,2):
        if not all(((b&m).bit_count()&1)==par for b,par in eqs):continue
        E=tuple((-1)**((m>>i)&1) for i in I)
        T=[[[E[i]*E[j]*E[k]*N[i][j][k] for k in I] for j in I] for i in I]
        assert all(sum(u[0] for u in B)==1 for B in T)
        star=tuple(next(j for j in I if T[i][j][0]) for i in I)
        assert all(T[i][j][k]==T[star[i]][k][j] for i,j,k in product(I,repeat=3))
        st['all positive']+=1
        if not divides:continue
        st['positive']+=1
        if sec:
            p=match(catalogue[11]['N'],T)
            assert p==(0,6,2,4,1,5,3)
            print('Ad12 to catalogue',p)
            continue
        choices=[]
        for i in I:
            if star[i]!=i:choices.append((0,))
            elif i and all(T[i][j][j]%2==0 for j in I):choices.append((-1,1))
            else:choices.append((1,))
        for nu in product(*choices):
            st['signs']+=1
            w=tuple(b*t for b,t in zip(E,nu))
            it=iter(rows)
            odd=True
            for g,d in sp:
                u=next(it)
                v=next(it) if d else (0,)*7
                if g%2 and (dot(w,u)!=u[0] or dot(w,v)):odd=False
            if odd:st['odd first']+=1
            Y=K.mul(Z,tuple(dot(w,v) for v in zip(*x)))
            image=K.add(K.const(Y[0]),K.scale(K.phi,Y[1]),K.scale(K.mul(K.phi,K.phi),Y[2]))
            # Direct variance, equivalent to half the sum of the three squared differences.
            def pv(t):
                a=K.add(t,K.scale(K.sig(t),-1))
                return K.tr(K.mul(a,a))//2
            a=K.c*pv(K.add(Z,Z,image))
            b=4*K.c*pv(K.add(Z,K.scale(image,-1)))
            if a+b<=9*L*L and (9*L*L-a-b)**2>=4*a*b:
                st['disk']+=1
                assert not odd
                print('disk sign, then odd exclusion',K.c,L,sp,nu,a,b)


def test():
    stats={sec:Counter() for sec in (False,True)}
    results=Counter()
    for c,Z,L,fs,sec in ref.spectra():
        K=K3(c)
        target={}
        for Y,sp,fr,h in ref.frames(c,Z,L,fs,sec):
            if any(Y[i][i]<=0 for i in I):continue
            A=flatten(sp,fr)
            if sec:
                A=tuple(zip(*h))+A
                sig=key(sp*4,A)
            else:sig=key(sp,A)
            target.setdefault(sp,{})[sig]=(A,Y)
        computed=frame_sets(K,Z,L,fs,sec)
        assert computed=={k:set(v) for k,v in target.items()},(c,Z,L,fs,sec,[(a,len(b)) for a,b in computed.items()],[(a,len(b)) for a,b in target.items()])
        for sp in target:
            for A,Y in target[sp].values():
                g=K.dualgram(Z,L)
                ours={tuple(zip(*X)) for X in systems(g,K.one,A)}
                theirs=set(ref.dim_rows(c,Z,L,Y))
                assert ours==theirs,(Z,L,sp,ours,theirs)
                for x in sorted(ours):signs(K,L,Z,A,sp,sec,x,stats[bool(sec)])
                results[bool(sec),'frames']+=1
                results[bool(sec),'gram']+=len(ours)
        print('Verified cubic frames and row systems',c,L,fs,sec,dict(results),flush=True)
    print(results)
    print(stats)
    assert results=={(False,'frames'):507,(False,'gram'):1118,(True,'frames'):74,(True,'gram'):79}
    assert stats[False]=={'norm':430,'divides':430,'all integral':48,'all positive':34,
                          'integral':32,'signs':30,'odd first':26,'positive':18,'disk':3}
    assert stats[True]=={'norm':16,'divides':16,'all integral':4,'all positive':2,'integral':1,'positive':1}
if __name__=='__main__':test()
