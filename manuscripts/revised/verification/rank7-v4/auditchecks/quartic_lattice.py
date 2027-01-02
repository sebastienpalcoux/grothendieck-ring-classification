"""Quartic field products and reconstruction (§10.6).
Use reduced bases in the old program as proposed witnesses ONLY.
Independently certify the complete dual lattice by its index, using
2-saturation and one residue condition of prime index at a time.
Use integer Schur complements and a graph of all unit vectors."""
from quartic_sizes import *
import quartic_r23_descent as search
from itertools import combinations
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def lin(a,x,b,y):return tuple(a*j+b*k for j,k in zip(x,y))
def basis(n):return [tuple(int(i==j) for i in range(n)) for j in range(n)]
def det(A):
    M=list(map(list,A))
    s=c=1
    for k in range(len(M)-1):
        if not M[k][k]:
            t=next((i for i in range(k+1,len(M)) if M[i][k]),None)
            if t is None:return 0
            M[t],M[k]=M[k],M[t]
            s=-s
        for i in range(k+1,len(M)):
            for j in range(k+1,len(M)):
                x=M[k][k]*M[i][j]-M[k][j]*M[i][k]
                assert not x%c
                M[i][j]=x//c
        c=M[k][k]
    return M[-1][-1]*s
@cache
def maximal(ds):
    K=Model(ds)
    L=[times(v,16) for v in basis(4)]
    N4=16**8*prod(ds)//(256*prod(K.diag))
    assert N4*256*prod(K.diag)==16**8*prod(ds)
    while det(L)**2>N4:
        for x in product((0,1),repeat=4):
            if not any(x):continue
            b=tuple(dot(x,v) for v in zip(*L))
            if any(t%2 for t in b):continue
            t=div(b,2)
            if integral(K,t):
                L[x.index(1)]=t
                break
        else:raise AssertionError(('Saturation',ds,L))
    assert det(L)**2==N4 and all(integral(K,v) for v in L)
    return [(*v,0,0,0) for v in L]+basis(7)[4:]
def equations(C,L,lines):
    # Each row z denotes dot(z,x) = 0 mod L. Take the intersection by
    # one prime index step at a time. No Hermite forms needed.
    index=1
    B=list(C)
    for w in lines:
        while True:
            r=[dot(z,w)%L for z in B]
            if not any(r):break
            f=gcd(*r,L)
            p=factor(L//f)[0][0]
            m=[(x//f)%p for x in r]
            i=next(k for k,a in enumerate(m) if a)
            h=pow(m[i],-1,p)
            for j,x in enumerate(m):
                if j!=i and x:B[j]=lin(1,B[j],-(x*h%p),B[i])
            B[i]=times(B[i],p)
            index*=p
    assert abs(det(B))==index*abs(det(C))
    return index
def valid_disc(d):
    if d==0:return False
    if d%4==1:return sf(abs(d)) and d!=1
    return d%4==0 and (d//4)%4 in (2,3) and sf(abs(d)//4)
def algebras(K,n,fs):
    if len(fs)==5:yield fs;return
    size,rem=divmod(n*prod(fs),prod(K.ds))
    if rem:return
    if isqrt(size)**2==size:yield fs
    if fs[0]==fs[2]:assert fs[1] in (5,6,8)
    if fs[0]!=fs[1]!=fs[2]:return
    b=fs[1];g=sum(fs)-2*b
    for d in range(-b,b+1):
        if not valid_disc(d) or 2*b%d:continue
        X=size//abs(d)
        if isqrt(X)**2*abs(d)!=size:continue
        if d<0 and isqrt(b//(-d))**2*(-d)!=b:continue
        yield g,d,2*b,b*b,2
def coordinates(D,F):
    K,w,n=D
    tr=cond(D)
    units=galois(K,w,co(K,w),n)
    if len(F)==5:
        g,d,A,B,x=F
        r=isqrt((A*A-4*B)//d)
        z=isqrt((x*x-4)//d)
        q=d%2
        assert A*A-4*B==d*r*r and x*x-4==d*z*z
        def times2(a,b,c,u):
            return a*c+(d-q)//4*b*u,a*u+b*c+q*b*u
        def tr2(a,b):return Q((2*a+q*b)*A-d*b*r,2*B)
        def star(x):return x if d>=0 else x[:5]+(x[5]+q*x[6],-x[6])
        tail=[(1,0) if x==2 or e==d else ((x-q*z)//2,z) for e in K.ds]
        I=(*ONE,1,1,0)
    else:
        g,b,c=F
        def times2(a,y,d,z):return a*d,y*z
        def tr2(a,y):return Q(a,b)+Q(y,c)
        def star(x):return x
        tail=[(1,1)]*3
        I=(*ONE,1,1,1)
    U=[(*u,1,*r) for u,r in zip(units,tail)]
    def mul(x,y):return (*mult16(K,x[:4],y[:4]),x[4]*y[4],*times2(*x[5:],*y[5:]))
    a=co(K,w)
    # trace of a coordinate vector in the common coordinate conventions
    Z=tuple(Q(c*d,64*n) for c,d in zip(a,K.diag))+(Q(1,g),tr2(1,0),tr2(0,1))
    assert dot(Z,I)==1
    L=lcm(16,*(x.denominator for x in Z))*16
    nu=tuple(int(x*L) for x in Z)
    def form(x,y):
        return dot(nu,mul(x,star(y)))
    # 0,...,6 on each generator span the algebra (degree seven).
    P={I}
    for u in U:
        R=set(P)
        for _ in range(6):
            R={mul(v,u) for v in R}
            P.update(R)
    if any(dot(nu,v)%L for v in P):return None
    b=basis(7)
    def scaled(a):return times(a,16)
    lines={div(tuple(form(v,scaled(e)) for e in b),16) for v in P}
    assert all(dot(nu,v)==form(v,I) for v in P)
    return I,L,lines,form,mul,star
def sphere(G,B,L):
    # The projection of the ellipsoid x^t G x<=L on the first r
    # coordinates is computed by eliminating the last variable.
    # Store an integral matrix for each inequality after cancellation.
    steps=[]
    while G:
        c=G[-1][-1]
        assert c>0
        steps.append((G,L))
        H=[tuple(c*a-x[-1]*b for a,b in zip(x[:-1],G[-1])) for x in G[:-1]]
        L*=c
        h=gcd(L,*(u for row in H for u in row))
        G=[div(r,h) for r in H]
        L//=h
    steps.reverse()
    def visit(x):
        G,L=steps[len(x)]
        c=G[-1][-1]
        b=dot(G[-1],x)
        r=L-sum(a*dot(row,x) for a,row in zip(x,G))
        d=b*b+c*r
        if d<0:return
        h=isqrt(d)
        for v in range(-((h+b)//c),(h-b)//c+1):
            if len(x)+1<len(steps):yield from visit(x+(v,))
            elif abs(c*v+b)==h and h*h==d:
                yield tuple(dot(x+(v,),z) for z in zip(*B))
    yield from visit(())
def graph(X,form,star):
    X=sorted(X)
    edges={x:{y for y in X if form(x,y)==0} for x in X}
    def find(Y,Z):
        if len(Z)==6:
            if {star(y) for y in Z}==set(Z):yield Z
            return
        while len(Y)+len(Z)>=6:
            v=min(Y);Y.remove(v)
            yield from find(Y&edges[v],Z+(v,))
    yield from find(set(X),())
def solve(D,fs,P,stats,signed=False):
    K,w,n=D
    name='signed' if signed else 'cyclic' if K.cyc else 'biquadratic'
    stats[name,'algebras']+=1
    F=target.Pair(*fs) if len(fs)==5 else fs
    proposal=search.trace_lattice(P,F)
    info=coordinates(D,fs)
    if info is None:
        assert proposal is None
        stats[name,'nonintegral']+=1
        return
    assert proposal is not None
    I,L,lines,form,mul,star=info
    C=maximal(K.ds)
    need=equations(C,L,lines)
    B,f,_,_=proposal
    X=set(search.sphere(B,f)) # supplies a reduced B as candidate data
    assert len(B)==6 and all(len(v)==7 and integral(K,v[:4]) for v in B)
    assert all(dot(x,y)%L==0 for x in (I,*B) for y in lines)
    assert abs(det([I]+B))==need*abs(det(C))
    assert form(I,I)==L and all(form(I,b)==0 for b in B)
    G=[[form(a,b) for b in B] for a in B]
    V=set(sphere(G,B,L))
    assert V==X
    stats[name,'unit vectors']+=len(V)
    take={v for v in V if (sign(K,v[:4])>0 if signed else sign(K,neg(v[:4],ONE))>=0)}
    frames=set(graph(take,form,star))
    theirs={tuple(sorted(Y)) for Y in search.frames(sorted(take),f) if set(map(star,Y))==set(Y)}
    assert frames==theirs
    stats[name,'frames']+=len(frames)
    out=[]
    for Y in sorted(frames):
        cols=(I,*Y)
        N=[[[form(mul(x,y),z) for z in cols] for y in cols] for x in cols]
        good=all(not a%L and (signed or a>=0) for A in N for b in A for a in b)
        if good:
            odd=sum((form(mul(x,x),star(x))//L)%2 for x in Y)
            out.append(odd)
            stats[name,'tables']+=1
            print('Integral table',K.ds,w,fs,'signed',signed,'odd diagonals',odd)
            if K.ds==(5,15,15):
                labels=[sum(t>0 for t in A[i]) for i,A in enumerate(N)]
                q=[labels.index(1+min(2*i,13-2*i)) for i in range(7)]
                for i,j,k in product(range(7),repeat=3):
                    assert N[q[i]][q[j]][q[k]]==L*int(abs(i-j)<=k<=min(i+j,13-i-j))
    yield from out
def check():
    stats=Counter()
    for P,fs in target.ordinary_spectra(Counter()):
        K=Model(P.K.ds)
        D=(K,P.w,P.n)
        A=set(algebras(K,P.n,fs))
        assert A==set(search.complementary_fields(P,fs))
        for y in sorted(A):
            odd=list(solve(D,y,P,stats))
            if not odd or P.n%2:continue
            for E,z in target.signed_spectra(P,y,Counter()):
                ev=list(solve((K,E.w,E.n),z,E,stats,True))
                assert set(ev).isdisjoint(odd)
    print('Lattice index, full sphere and table checks',dict(stats))
    for name,vals in [('cyclic',(50,229,3)),('biquadratic',(91,157,1)),('signed',(1,1,1))]:
        assert tuple(stats[name,k] for k in ('algebras','frames','tables'))==vals
if __name__=='__main__':check()
