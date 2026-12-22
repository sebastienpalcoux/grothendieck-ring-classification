"""The final transitive signed supplement at rank eight.

Run as `python3 quartictransitive.py`. Rational witnesses, verified here
as integer inequalities, are read from quartictransitive.json.
"""
from math import gcd, isqrt, prod
from pathlib import Path
from itertools import combinations_with_replacement, product
from collections import Counter
from fractions import Fraction
import json
from quartictransitivecuts import (
    FIELDS, GRID, t, Q, s, o, r, z, one, mul, sub, le, ge, Poly, verify
)
from quartic_field import (
    Field, ONE, ZERO, rays, fourier_num, minus, scale, plus, divide,
    integral_basis
)
from quartictracedual import radical, evaluate
from quarticsignedbounded import fields, keep
from quarticordinarylarge import quartic


class Tape:
    def __init__(self,data):
        self.i=0
        self.data=data

    def __call__(self,poly,extra,required=False):
        w=self.data[self.i]
        self.i+=1
        assert w is not None or not required
        if w is None:return False
        assert verify(poly,w,extra), (self.i,poly.ds)
        return True


def orientations():
    for ds,alternate in fields():
        if not keep(ds,True,True):continue
        d,b,c=ds
        if b==c:
            if b<=32:
                assert not alternate
                yield ds,True
            if d in (5,8,12):
                assert not alternate
                yield ds,False
        else:
            for g in ds:
                if g in (5,8,12):yield (g,*[h for h in ds if h!=g]),False


def height(ds,gen,N):
    """Prove F < N by Fourier inversion. Round every radical upwards."""
    d,b,c=ds
    def root(u,v):
        return isqrt(u*GRID*GRID//v)+1
    tiny=GRID//10**7
    # Two involutions use just the unweighted projections.
    if not gen and ds==(5,17,85):
        return ((4*GRID+N-1)//N+tiny+root(2,5)+root(1,17)+root(1,85)
                < GRID)
    err=(8*GRID+N-1)//N+4*root(7,N)
    if not gen and ds==(5,15,15):
        return err+tiny+root(8,5)+2*root(2,15) < 2*GRID

    # Upper bound for 14(2-T) + 18T + 9s.
    total=14*err+tiny
    for i,g in enumerate(ds):
        faithful=b==c and i>0
        m=2 if faithful and d==5 and g%2 else 4
        k=2 if g%2==0 else 4 if not faithful and g%8==5 else 0
        a2=(162 if faithful else 0) if gen else (324 if i==0 else 0)
        if k:
            total+=root(m*((196+a2)*k+81),k*g)
        else:
            total+=root(m*(196+a2),g)+9*root(1,g)
    return 32*total < (28*32+181)*GRID


def bounds(N):
    u=isqrt(8*GRID*GRID//N)+1
    return [le(r[0],1,N),le(z[0],u,GRID),ge(z[0],-u,GRID)]


def pin(values,start=0):
    for i,h in enumerate(values,start):
        yield le(o[i],1,int(h))
        if isinstance(h,int):yield ge(o[i],1,h)


def ordinary(ds):
    """Each test imposes the negation of a claimed bound."""
    assert ds in (FIELDS[0],FIELDS[1],FIELDS[4])
    c=Poly(ds)
    yield 'lower',c,[le(s,1,5)]
    yield 'upper',c,[ge(s,3,5)]
    yield 'quartic',Poly(ds,True),[le(o[0],1,30)]
    assert not list(quartic(ds))
    costs={0:(0,0,2),5:(5,GRID//5,2),8:(8,GRID//2,2),40:(40,9*GRID//10,2)}
    axes=[5] if ds[-1]==20 else [5,8,40]
    for g,h in combinations_with_replacement([0,*axes],2):
        if not h or (g==0 and ((h==5 and ds!=FIELDS[4]) or (h==8 and ds==FIELDS[0]))):continue
        yield ('pairs',g,h), Poly(ds,False,[costs[g],costs[h]]), []
    if ds!=FIELDS[4]:
        for g,a in [(5,200),(5,555),(8,500),(8,888)]:
            if ds==FIELDS[1] and g==8:continue
            c=Poly(ds,False,[(g,a*GRID//1000,2),(0,0,1),(0,0,1)])
            if a in (200,500):
                tests=[(10,10),('12','12')]
                if a==500:tests.extend([(4,4),(4,'20'),(8,8),(8,'16')])
            else:
                tests=[(4,4),(4,'12'),(8,8),(8,'16')]
            for values in tests:
                yield ('one',g,a,values), c, list(pin(values,1))
    c=Poly(ds,False,[(0,0,1)]*4)
    tests=[(4,'12','12','20'),(8,8,8,32)]
    if ds!=FIELDS[0]:
        tests.extend([(4,12,12,12),(8,8,8,16),(8,8,8,24)])
    if ds==FIELDS[4]:
        tests.append((8,8,8,8))
    for values in tests:yield ('rational',values), c, list(pin(values))


def ordering(ds,gen,K):
    if not K.cyclic:return [0,*(K.ds.index(d)+1 for d in ds)]
    return [0,2,1,3] if gen else range(4)


def enclose(ds,gen,K,W,m):
    """Return positions of W/m to within ten units of 10^-20."""
    roots=radical(K,10**60)
    def value(v):
        b=evaluate(v,roots)*10**20//(16*m*roots[0])
        for sign in (-1,1):
            x=minus(scale(v,10**20),scale(ONE,m*(b+10*sign)))
            assert K.sign(x)*sign<0
        return b
    w=K.orbit(W)
    return [value(w[i]) for i in ordering(ds,gen,K)]


def bind(ds,gen,K,W,m,M,target):
    v=enclose(ds,gen,K,W,m)
    extra=[]
    for i,b in enumerate(v):
        L=sub(mul(10**20*M,target[i]),mul(b,sub(one,t)))
        extra.extend((ge(L,-10),le(L,10)))
    return extra


def scales(ds,gen,K,N,counts):
    """F=lV. Use the exact d-number, scale and reciprocal tests."""
    mode=1 if gen else K.ds.index(ds[0])
    d=K.ds[mode]
    for V,m in rays(K,N,N,N):
        counts['rays']+=1
        if any(K.sign(minus(V,b))<=0 for b in K.orbit(V)[1:]):continue
        A=K.adjugate(V)
        M,rem=divmod(A[0],4*m)
        assert not rem and M>0
        lo=(100*M)//74+1
        hi=min(16*N//V[0],(100*M-1)//43)
        if hi<lo or K.sign(minus(scale(V,lo),scale(ONE,N)))>0:continue
        W=fourier_num(K,A)
        L=[]
        for l in range(lo,hi+1):
            if m*l**4%K.disc:continue
            T=l-M
            H=32*m*m*l*l
            if any(g*w>H*gcd(g,4) for g,w in zip(K.ds,W)):continue
            nu=2 if gen else 1
            extra=32*m*m*T*T//nu
            if d*(W[mode]+extra)*10**7>H*(gcd(d,4)*10**7+d):continue
            if K.sign(minus(scale(V,l),scale(ONE,N)))>0:break
            L.append(l)
        if L:yield V,m,A,M,L


def addv(x,y,k):
    return tuple(a+k*b for a,b in zip(x,y))
def gram(K,L,A,m):
    def f(x,y):
        z=K.mul(K.mul(x,y),A)[0]
        assert z%(4*m)==0
        return z//(4*m)
    return [[f(x,y) for y in L] for x in L]
def reduce(K,L,A,m):
    while True:
        G=gram(K,L,A,m)
        I=sorted(range(4),key=lambda j:G[j][j])
        if I!=[0,1,2,3]:
            L=[L[j] for j in I]
            continue
        change=False
        for i in range(3):
            for j in range(i+1,4):
                if 2*abs(G[i][j])>G[i][i]:
                    t=(2*G[i][j]+G[i][i])//(2*G[i][i])
                    L[j]=addv(L[j],L[i],-t)
                    change=True
        if not change:return L,G
def schur(G,B):
    seq=[(G,B)]
    for j in range(3):
        G=[[G[j][j]*G[i][k]-G[i][j]*G[j][k] for k in range(4)] for i in range(4)]
        B=B*seq[-1][0][j][j]
        g=gcd(B,*[x for row in G for x in row])
        G=[[x//g for x in row] for row in G]
        B//=g
        seq.append((G,B))
    return seq
def vec(X,Y,s):
    return tuple(a+s*b for a,b in zip(X,Y))
def enumerate_c(K,V,m,l):
    A=K.adjugate(V)
    L,G=reduce(K,list(integral_basis(K.ds)),A,m)
    B=8*l
    seq=schur(G,B)
    co=[K.mul(z,A) for z in L]
    # c^2 == lV mod 2
    masks={}
    for bits in product([0,1],repeat=4):
        w=scale(V,-(l%2))
        for x,e in zip(L,bits):
            if e:w=plus(w,K.mul(x,x))
        if all(i%2==0 for i in w) and K.integral(divide(w,2)):
            masks.setdefault(bits[1:],[]).append(bits[0])
    zs=[0]*4
    def rec(i,U):
        g,bound=seq[i]
        a=g[i][i]
        b=sum(g[i][j]*zs[j] for j in range(i+1,4))
        c=sum(g[j][k]*zs[j]*zs[k] for j in range(i+1,4) for k in range(i+1,4))
        d=b*b+a*(bound-c)
        if d<0:return
        w=isqrt(d)
        lo=(-w-b+a-1)//a;hi=(w-b)//a
        if i:
            for x in range(lo,hi+1):
                zs[i]=x
                yield from rec(i-1,vec(U,co[i],x))
        else:
            z0,z1,z2,z3=U
            x0,x1,x2,x3=co[0]
            for bit in masks.get(tuple(j%2 for j in zs[1:]),[]):
                for x in range(lo+(lo-bit)%2,hi+1,2):
                    C=(z0+x*x0,z1+x*x1,z2+x*x2,z3+x*x3)
                    yield C,a*x*x+2*b*x+c
    yield from rec(3,ZERO)

def indicators(ds,gen,K,V,m,A,M,l):
    """Output adj(V)c and the signed supplement norm times l."""
    mode=1 if gen else K.ds.index(ds[0])
    T=l-M
    lo=max(abs(l-2*T),(l+1)//2-T)
    m2=32*m*m
    H=m2*l*l
    for C,norm in enumerate_c(K,V,m,l):
        q=l-C[0]//(4*m)
        assert C[0]%(4*m)==0
        if q<lo or q>l or norm*T+q*q>8*T*l:continue
        ok=True
        for i,W in [(0,C),(1,plus(A,C)),(-1,minus(A,C))]:
            for j,(h,w) in enumerate(zip(K.ds,fourier_num(K,W))):
                x=0
                if j==mode or (gen and j==2):x=m2*(q+i*T)**2//(2 if gen else 1)
                b=gcd(h,4) if not i else 4
                if i and j>0 and K.cyclic and K.ds[0]==5 and h%2:b=2
                if h*(w+x)*10**7>H*(b*10**7+h):
                    ok=False
                    break
            if not ok:break
        if ok:yield C,norm


def data(ds,gen,N,tape,counts):
    """After field bounds test all scales, then indicator residues."""
    K=Field(tuple(sorted(ds)))
    c=Poly(ds,gen=gen)
    for V,m,A,M,L in scales(ds,gen,K,N,counts):
        counts['reciprocal']+=1
        counts['scales']+=len(L)
        U=bind(ds,gen,K,A,m,M,r)
        e=U+[ge(t,L[0]-M,L[0]),le(t,L[-1]-M,L[-1])]
        if tape(c,e):continue
        counts['interval']+=1
        for l in L:
            E=U+[ge(t,l-M,l),le(t,l-M,l)]
            if len(L)>1 and tape(c,E):continue
            counts['individual']+=1
            choices=[]
            for C,norm in indicators(ds,gen,K,V,m,A,M,l):
                counts['indicators']+=1
                H=E+bind(ds,gen,K,C,m,M,z)
                if not tape(c,H):choices.append((C,norm,H))
            if choices:
                counts['final']+=1
                counts['finalc']+=len(choices)
                yield K,V,m,A,M,l,E,choices


def residues(ds,gen,K,m,A,l):
    """All traces for beta modulo l, assuming Tr(beta/F)=1/2."""
    L=integral_basis(K.ds)
    def tr(B):
        a,b=divmod(K.mul(A,B)[0],4*m)
        assert not b
        return a
    h0=list(map(tr,L))
    j0=ordering(ds,gen,K)[1]
    for j in ([j0,3] if gen else [j0]):
        D=[K.orbit(b)[j] for b in L]
        h1=list(map(tr,D))
        h2=[[tr(K.mul(b,d)) for d in D] for b in L]
        for x in product(range(l),repeat=4):
            if (sum(i*a for i,a in zip(x,h0))-l//2)%l:continue
            n=(-sum(i*a for i,a in zip(x,h1))-l//2)%l
            H=-sum(a*b*h2[i][k] for i,a in enumerate(x)
                   for k,b in enumerate(x))%l
            assert 2*n%l==2*H%l==0
            if K.ds==(8,16,16) and m==8:
                assert (not n or (gen and not H))


def analyze(ds,gen,K,V,m,A,M,l,E,choices,counts,tape):
    def squares(x):
        return tuple(Fraction(i,32*m*m*l*l) for i in fourier_num(K,x))
    R=squares(A)
    if not gen and ds in FIELDS[:2] and l!=4:
        counts['ordinary']+=1
        if ds==FIELDS[0]:
            assert 16*M!=9*l and R[1]
        for label,poly,extra in ordinary(ds):
            if ds!=FIELDS[0] or l!=24:
                assert tape(poly,extra+E,True), (ds,l,label)
                continue
            for C,norm,H in choices:
                if tape(poly,extra+H):continue
                assert 4*(l-M+l-C[0]//(4*m))<=3*l
                for i in range(6,19):
                    assert tape(poly,extra+H+[ge(s,i,l),le(s,i,l)],True), (ds,l,label,i)
        return
    if ds==(5,15,15):
        assert not gen and m==1 and l==15 and R[1]==Fraction(1,15)
        counts['odd']+=1
        return
    if ds==(8,12,24) and m==1 and l==12:
        assert M==8 and R[2]==Fraction(1,6)
        assert all(C[0]==4*m*M for C,_,_ in choices)
        assert all(b[0]%16==0 for b in integral_basis(K.ds))
        counts['third']+=1
        return
    assert 2*M==l and l<=16
    assert all(C[0]==4*m*l for C,_,_ in choices)
    residues(ds,gen,K,m,A,l)
    counts['half']+=1
    if gen:
        assert ((ds==(8,16,16) and m==8 and R[1]==Fraction(1,16))
                or (ds==(5,20,20) and R[1]==Fraction(1,20)))
        return
    d=ds[0]
    if d==12:
        assert R[K.ds.index(d)]==Fraction(1,12)
        assert (ds[-1]==24 and R[2]>=Fraction(1,24)) or ds[-1]==60
    elif ds==(8,5,40):
        assert R[1:]==(Fraction(1,8),Fraction(1,40))
    elif ds==(8,16,16) and m==2:
        assert R[0]==Fraction(1,8)
        for C,norm,H in choices:
            assert R[1]+squares(C)[1]==Fraction(5,32)
    else:
        assert ((ds==(8,16,16) and m==8 and R[1]==Fraction(1,16))
                or (ds==(8,12,24) and
                    R==(Fraction(1,8),Fraction(1,12),Fraction(1,24))))


def run(tape=None):
    if not __debug__:raise SystemExit("Assertions must be enabled")
    if tape is None:tape=Tape(json.loads(Path(__file__).with_suffix(".json").read_text()))
    counts=Counter()
    for ds,gen in orientations():
        counts['orientations']+=1
        N=10**4
        if not gen and ds in FIELDS:
            N={FIELDS[1]:20000,FIELDS[4]:200000}.get(ds,10**8)
        if not gen and ds in (FIELDS[0],FIELDS[1],FIELDS[4]):
            e=bounds(N)
            for label,poly,extra in ordinary(ds):
                assert tape(poly,extra+e,True), (ds,label)
        else:
            assert height(ds,gen,N),(ds,gen,N)
            counts['direct']+=1
        for item in data(ds,gen,N,tape,counts):
            analyze(ds,gen,*item,counts,tape)
    for ds in [(8,12,24),(8,16,16)]:
        for _,_,_,t0,f in quartic(ds,1000):
            if t0!=Fraction(1,2):continue
            if ds[1]==12:assert 1000*f[2]>22
            else:assert 1000*f[1]>39 or 1000*f[0]>74
    assert tape.i==len(tape.data)
    print(sorted(counts.items()))
    print('Exact linear certificates',sum(w is not None for w in tape.data))


if __name__=='__main__':
    assert __debug__
    run(Tape(json.loads(Path(__file__).with_suffix('.json').read_text())))
