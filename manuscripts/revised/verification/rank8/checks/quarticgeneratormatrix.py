"""Constant matrices for a small pair of signed reciprocal lengths.

This part of the bounded case also works for a moving involution.
Each signed supplementary orbit sum is on its unnormalized scale.
"""
from itertools import combinations
from quarticboundedbeta import (Pair, amounts, cache, ceil, gcd, isqrt,
    prod, product, valuation2, values)


def blockisolated(b):
    p=b.p
    if isinstance(p,Pair):return valuation2(b.m)*2+valuation2(p.n)==valuation2(p.g)
    return b.m%2

def matrix(t):
    X=t.G
    G=len(X);M=t.M
    assert 1<=G<=3
    I=[blockisolated(b) for b in X]
    if any(i and b.a!=b.c for i,b in zip(I,X)):return
    if t.r.rational==(5,5):return
    if any((p.n*p.m*p.m)%p.g for p in t.r.pairs):return
    # R0=4(D-V); R+=2(D+V+2A)-mm^t; R-=2(D+V-2A)
    A=[2*b.a*(M//b.m) for b in X]
    V=[2*b.c*(M//b.m) for b in X]
    l=[b.l for b in X]
    x=(4*(M-t.Q),2*(t.Q+2*t.T-M),2*(M+t.Q-2*t.T))
    assert min(x)>=0
    y=[(-4*k,2*(k+2*a-m*M),2*(k-2*a)) for k,a,m in zip(V,A,l)]
    if any(x[j]==0 and r[j] for r in y for j in range(3)):return
    D=prod(h for h in x if h)
    # Removed first coordinate, scaled by M D.
    def L(i,j):
        return tuple(u*v*(D//w) if w else 0 for u,v,w in zip(y[i],y[j],x))
    diag=[(8-m)*m*M*D-sum(L(i,i)) for i,m in enumerate(l)]
    if min(diag)<0:return
    pos=list(combinations(range(G),2))
    choices=[]
    for i,j in pos:
        lo=L(i,j)
        k=-(l[i]*l[j]*M*D+sum(lo))
        if k*k>diag[i]*diag[j]:return
        c=isqrt(diag[i]*diag[j])
        uv=[(ceil(2*a+k-c,2*D),(2*a+k+c)//(2*D)) for a in lo]
        g=gcd(X[i].m,X[j].m)
        H=M//g
        if X[i].l==2 and X[j].l==2 and isinstance(X[i].p,Pair) and isinstance(X[j].p,Pair):
            H*=2
        S=[]
        for v in range(ceil(-uv[0][1],4*H)*H,-uv[0][0]//4+1,H):
            a0=max(uv[1][0]-2*v+M*l[i]*l[j],2*v-uv[2][1])
            a1=min(uv[1][1]-2*v+M*l[i]*l[j],2*v-uv[2][0])
            if I[i] or I[j]:a0=max(a0,4*v);a1=min(a1,4*v)
            for a in range(ceil(a0,4*H)*H,a1//4+1,H):
                if isinstance(X[i].p,Pair) and X[j].l==1 and any(z%(2*(M//X[j].m)) for z in (a,v)):continue
                if isinstance(X[j].p,Pair) and X[i].l==1 and any(z%(2*(M//X[i].m)) for z in (a,v)):continue
                S.append((a,v,tuple(D*z-u for z,u in zip((-4*v,2*v+4*a-M*l[i]*l[j],2*v-4*a),lo))))
        if not S:return
        choices.append(S)
    def good(C):
        for n,i in enumerate(X):
            if isinstance(i.p,Pair) and i.l==2:
                if any(sum(c[k] for p,c in zip(pos,C) if n in p)%(2*(M//i.m)) for k in (0,1)):return False
        # Residual offdiag matrix with row sums zero.
        if G==1:return True
        if G==2:return max(C[0][2])<=0
        for u,v,w in zip(*(h[2] for h in C)):
            if u+v>0 or u+w>0 or v+w>0 or u*v+u*w+v*w<0:return False
        return True
    for C in product(*choices):
        if good(C):yield tuple((a,v) for a,v,z in C)

def psd(A):
    while A:
        r=A[0]
        if r[0]<0:return False
        if r[0]==0:
            if any(r):return False
            A=[w[1:] for w in A[1:]]
        else:
            A=[[r[0]*z-w[0]*j for j,z in zip(r[1:],w[1:])] for w in A[1:]]
    return True

def af(t,w):
    X=t.G;K=len(X);M=t.M
    C=[[0]*K for i in X]
    A=[r.copy() for r in C];V=[r.copy() for r in C]
    for (i,j),(a,v) in zip(combinations(range(K),2),w):
        A[i][j]=A[j][i]=a;V[i][j]=V[j][i]=v
    for i,b in enumerate(X):
        C[i][i]=b.l*M
        A[i][i]=b.l*M-sum(A[i])-4*b.a*(M//b.m)
        V[i][i]=b.l*M-sum(V[i])-4*b.c*(M//b.m)
    return C,A,V

def constantforms(t,W):
    M=t.M;X=t.G;K=len(X);ran=range(K)
    D,A,V=af(t,W)
    # Compute numerator (D+d A+e V - c mm^t/8) * 8M
    mats=[(1,1,0,2),(1,0,1,2),(1,1,1,3),(1,-1,1,1),(2,3,1,6),(2,-3,1,0)]
    out=[]
    for h,d,e,c in mats:
        H=[[8*(h*D[i][j]+d*A[i][j]+e*V[i][j])-M*c*X[i].l*X[j].l for j in ran] for i in ran]
        if not psd(H):return
        if c:out.append((H,c))
    # Last (joint) block of Lemma quarticlongcuts.
    H=[[8*((D[i%K][j%K]+V[i%K][j%K]) if min(i,j)>=K else 2*A[i%K][j%K] if max(i,j)>=K else 2*D[i][j])-2*M*X[i%K].l*X[j%K].l for j in range(2*K)] for i in range(2*K)]
    if not psd(H):return
    out.append((H,2))
    return out

def valid(H,c,M,v):
    # v = 4 M (c_vector - m_vector/4).
    return psd([[M*z-c*x*y for z,y in zip(r,v)] for r,x in zip(H,v)])

@cache
def opts(b):
    return tuple(x for x in amounts(b) if values(0,b.p,b.l,x,False))

def constants(t,W):
    L=constantforms(t,W)
    if L is None:return
    X=t.G;K=len(X);M=t.M
    choices=[]
    for i,b in enumerate(X):
        mx=min(M*H[i][i]//c for H,c in L)
        z=[(j,h) for j in opts(b) if (h:=8*j*(M//b.m)-M*b.l)**2<=mx]
        if not z:return
        choices.append(z)
    for u in product(*choices):
        B,v=zip(*u)
        S=M-sum(j*(M//b.m) for j,b in zip(B,X))
        if 100*S<=24*M:continue
        if 3*(S*S+(M-S)**2)>M*(M+t.Q+t.T):continue
        if all(valid(H,c,M,v if len(H)==K else v+v) for H,c in L):
            yield S,B


def sums(table):
    seen=set()
    for cells in matrix(table):
        for S,B in constants(table,cells):
            if B not in seen:
                seen.add(B)
                yield S,B
