"""Quadratic supplementary codegrees on a quartic dimension ray, s >= t.

The enumeration starts with a dimension ray. The traces on the signed
order give the congruences used here. No precomputed table is read.
"""
from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
from functools import cache
from itertools import combinations
from math import gcd, isqrt, lcm, prod
from quartic_field import (ONE, Field, scale, minus, hnf, divide, quadratic_rays,
                           fourier_num, galois_units)
from quarticlow import Pair, scale_test
from quartictracedual import evaluate, radical, gdisc
from quarticsignedfinite import B, biquadratic_rays, cyclic_rays
from quarticplusfields import fields


def pair_values(K,z):
    # The first quadratic radical at (40,80,80) is sqrt(10).
    d=K.ds[z.i-1];D=K.diagonal[z.i]
    factor=isqrt(d//D)
    assert factor*factor*D==d
    for e in (-1,1):
        a=[8*z.X*z.m,0,0,0]
        a[z.i]=8*z.Y*z.m*e*factor
        yield tuple(a)

def basic(K,R,C,S,c):
    D=radical(K,B)
    rays=cyclic_rays(K,R,S,C) if K.cyclic else biquadratic_rays(K,R,S,C,8)
    for w,n in rays:
        c['rays']+=1
        if n>R*S*S*C:continue
        a=K.adjugate(w)
        if a[0]<n:continue
        z=a[0]
        F=fourier_num(K,a)
        if any(d*v*85**2>32*gcd(d,4)*z*z*250**2 for d,v in zip(K.ds,F)):continue
        c['mode']+=1
        r=tuple(evaluate(g,D)//(4*z) for g in K.orbit(a))
        u=r[0]
        if min(r[1:])<u-6:continue
        v,y,k=sorted(r[1:])
        if y*S<B-3*S:continue
        hmin=max(1,z//(4*n)+1)
        if n*hmin**4>R*S*S*C:continue
        if any(K.sign(minus(w,g))<=0 for g in K.orbit(w)[1:]):continue
        if any(K.sign(minus(scale(ONE,C),scale(g,hmin)))<0 for g in K.orbit(w)[1:]):continue
        if sum(K.sign(minus(scale(ONE,S),scale(g,hmin)))<0 for g in K.orbit(w)[1:])>1:continue
        c['shape']+=1
        U=galois_units(K,w,a,n)
        X=[]
        for i,l in ([(1,1)] if K.cyclic else combinations(K.axes,2)):
            g=scale_test(K,a,n,U,i,l)
            if g<hmin:continue
            X.append((i,l,g))
        if not X:continue
        c['real']+=1
        yield K.ds,K.alternate,w,n,z//(4*n),X,hmin,r

def caps(ds,r):
    m=max(r)
    def safe(t,T):
        # unit 1e5
        L=100000
        Q=max(L-2*T,2*t-L,L//2-t-(T-t))
        for i,d in enumerate(ds,1):
            v=1+int(ds[1]==ds[2] and i!=1)
            x=(r[0]+r[i]+7)*T//B+1
            y=(B-m+5)*T//B+1
            if t>(isqrt(v*gcd(d,4)*L*L//d)+1)+2*x:return False
            if t+Q>isqrt(4*v*L*L//d)+1+4*x+2*(isqrt(7*x*L)+1):return False
            if t+Q>isqrt(4*L*L//d)+1+4*y+2*(isqrt(7*y*L)+1):return False
        return True
    vals=[k for k in range(8000,100000,1000) if safe(k,k+1000)]
    if vals:return (vals[0],vals[-1]+1000)

def limits(ds,o,w,n,M,X,l,r):
    q=caps(ds,r)
    if not q:return
    K=Field(ds,o)
    a=K.adjugate(w)
    s=fourier_num(K,a)
    h=max(l,(100000*M+q[1]-1)//q[1],max(isqrt(d*x//(32*n*n*gcd(d,4))) for d,x in zip(ds,s)))
    H=100000*M//q[0]
    if h>H:return
    for i,j,g in X:
        if g<h:continue
        yield h,H,i,j,g

@cache
def trdata(d,H):
    return sorted(((v,u//v,Y,V-2) for v,u,Y,V in quadratic_rays(d,d*H*H+10,1)
                   if Y and u//v<=H),key=lambda z:z[-1])
def nm(K,w,n,axes):
    a=K.adjugate(w)
    U=galois_units(K,w,a,n)
    def tr(c):
        x=K.mul(a,c)[0]-a[0]
        assert x%(4*n)==0
        return x//(4*n)
    T=[]
    for i in axes:
        X=U[i];Y=K.mul(X,X)
        T.append((tr(Y),tr(K.mul(X,Y)),tr(K.mul(Y,Y))))
    return T


def primes(bound):
    n=bytearray([1])*(bound+1)
    for p in range(2,bound+1):
        if not n[p]:continue
        yield p
        for k in range(p*p,bound+1,p):
            n[k]=0

TRIAL=tuple(primes(100000))
# Numbers dividing the gcds on several of the longest rays.
# These only accelerate trial division.
EXTRA=(370248451,1321442641,2971215073,6643838879)

@cache
def factor(g):
    if g==1:return ()
    for p in TRIAL:
        if p*p>g:return (g,)
        if g%p==0:return (p,)+factor(g//p)
    if isqrt(g)**2==g:return 2*factor(isqrt(g))
    for p in EXTRA:
        if g>p and g%p==0:return factor(p)+factor(g//p)
    p=100001
    while p*p<=g:
        if g%p==0:return (p,)+factor(g//p)
        p+=2
    return (g,)

def divisors0(g,M):
    u=[1]
    for p,a in Counter(factor(g)).items():
        old=u[:]
        w=1
        for _ in range(a):
            w*=p
            u.extend(y*w for y in old if y*w<=M)
    return u

def scales2(g,h,H):
    if g<h:return []
    if min(H-h,g//h)<10000:
        if H-h<g//h:return [k for k in range(h,H+1) if g%k==0]
        return [g//k for k in range((g+H-1)//H,g//h+1) if g%k==0]
    return [k for k in divisors0(g,H) if k>=h]

def collect(row):
    ds,o,w,n,M,X,l,r=row
    K=Field(ds,o)
    A=K.adjugate(w)
    units=galois_units(K,w,A,n)
    scales=defaultdict(list)
    for h,H,i,j,g in limits(*row):
        for f in scales2(g,h,H):
            if n*f**4%K.disc:continue
            if any(d*v>32*gcd(d,4)*n*n*f*f for d,v in zip(ds,fourier_num(K,A))):continue
            scales[f].append((i,j))
    if not scales:return
    singles={}
    for f,axes in scales.items():
        ix=sorted(set(a for i,j in axes for a in (i,j)))
        for i in ix:
            if K.cyclic:break
            if not all(tuple(sorted((i,j))) in axes for j in K.axes if j!=i):continue
            if i not in singles:singles[i]=scale_test(K,A,n,units,i,i)
            if singles[i] and not singles[i]%f:axes.append((i,i))
        yield f,axes

@cache
def pell(d,n):
    return trdata(d,2**n)
@cache
def divs(h):
    return sorted(divisors0(h,h))
def axes1(d,L,C,D,F,h,i,W):
    for v,u,Y,V in pell(d,L.bit_length()):
        if u>L or (D-(V+3)*C)%h or (F-(V*V+5*V+6)*C)%h:continue
        x0=(V*u)
        g=gcd(h,x0)
        if C%g:continue
        r=h//g
        v0=-(C//g)*pow(x0//g,-1,r)%r if r>1 else 0
        upper=min(L//u,isqrt(W*(V+4)//(2*d*V))//u)
        if upper<v0 or upper<1:continue
        vals=range(v0 or r,upper+1,r)
        if upper//r>20:
            Z=divs(gcd(h,C))
            vals=(k for k in Z[:bisect_right(Z,upper)] if k%r==v0)
        for k in vals:
            if h%k==0:
                yield k*u,Pair(i,h//k,v,u,V+2,u*v,Y)
def singles(K,M,h,i,C,D,F,W):
    L=h-M;d=K.ds[i-1]
    if L<3:return
    for t,a in axes1(d,L-2,C,D,F,h,i,W[i]):
        R=L-t
        lo=h//R+1;hi=min(h,2*h//R)
        if hi<lo or hi<4:continue
        vals=range(max(4,lo),hi+1)
        if hi-lo>50:
            Z=divs(h)
            vals=Z[bisect_left(Z,max(4,lo)):bisect_right(Z,hi)]
        for g in vals:
            if h%g:continue
            if h%(R-h//g):continue
            k=h//(R-h//g)
            assert k>=g
            yield (a,),(g,k)
def same(K,M,h,i,C,D,F,W):
    L=h-M;d=K.ds[i-1];G=W[i]
    if L<2:return
    ps=pell(d,L.bit_length())
    C1=C;C2=D-3*C;C3=F-5*D+9*C
    for e,(v,u,Y,V) in enumerate(ps):
        if u>=L:continue
        if d*V*L*L>G*(V+4):continue
        for w,y,B,R in ps[e:]:
            if y+u>L:continue
            if (C2-(V+R)*C1-V*R*L)%h:continue
            if (C3-(V+R)*C2+V*R*C1)%h:continue
            g=gcd((R-V)*y,h)
            if (C1+V*L)%g:continue
            t=h//g
            k0=(-(C1+V*L)//g)*pow((R-V)*y//g,-1,t)%t if t>1 else 0
            high=min((L-u)//y,isqrt(G*(R+4)//(2*d*R))//y)
            if R==V:high=min(high,L//(2*y))
            if high<k0 or high==0:continue
            vals=range(k0 or t,high+1,t)
            if high//t>20:
                Z=divs(gcd(h,C1+V*L))
                vals=(k for k in Z[:bisect_right(Z,high)] if k%t==k0)
            for k in vals:
                if h%k or (L-k*y)%u:continue
                a=(L-k*y)//u
                if h%a:continue
                if 2*d*(V*(u*a)**2*(R+4)+R*(y*k)**2*(V+4))>G*(V+4)*(R+4):continue
                yield (Pair(i,h//a,v,u,V+2,u*v,Y),Pair(i,h//k,w,y,R+2,y*w,B)),()
def multiple(K,M,h,i,j,A,W):
    L=h-M;di=K.ds[i-1];dj=K.ds[j-1]
    a={}
    for k,v in axes1(di,L-1,*A[j],h,i,W[i]):
        a.setdefault(k,[]).append(v)
    if not a:return
    for k,v in axes1(dj,L-1,*A[i],h,j,W[j]):
        for u in a.get(L-k,[]):
            yield (u,v),()
def lists(row,scales,c):
    ds,o,w,n,M,X,l,r=row
    K=Field(ds,o)
    a=K.adjugate(w)
    U=galois_units(K,w,a,n)
    A=dict(enumerate(nm(K,w,n,(1,2,3)),1))
    b=fourier_num(K,a)
    for h,axes in scales:
        if h-M<2:continue
        assert all(d*x%(32*n*n)==0 for d,x in zip(ds,b) if d in (ds[:1] if K.cyclic else ds))
        W={i:gcd(d,4)*h*h-d*x//(32*n*n) for i,(d,x) in enumerate(zip(ds,b),1)}
        for i,j in axes:
            if i==j:
                l0=1 if i!=1 else 2
                opts=[singles(K,M,h,i,*A[l0],W),same(K,M,h,i,*A[l0],W)]
            else:
                opts=[multiple(K,M,h,i,j,A,W)]
            for gen in opts:
                for V,F in gen:
                    akey=(len(V),i==j)
                    c['raw',akey]+=1
                    if any(not K.integral(divide(X,N)) if not any(g%N for g in X) else True
                        for v in V for N in [v.v*v.m*v.m]
                        for Y in pair_values(K,v) for X in [K.mul(scale(w,h),Y)]):continue
                    c['int',akey]+=1
                    yield h,V,F

def data(K,w,n,U):
    x=gdisc(K,U)
    L=hnf([ONE]+[z for u in U[1:] for z in K.orbit(u)])
    L=hnf([K.mul(v,z) for v in L for z in L])
    disc=4**4*prod(K.diagonal)*prod(q[i] for i,q in enumerate(L))**2//16**8
    assert not x%disc and not disc%K.disc
    return L,disc
def caps1(ds,M,h,V,F,r):
    # Pair and single-entry bounds for every nonprincipal mode.
    T=M*B//h
    L=max(B-2*T-2,2*T-B,B//2-T-1,0)
    U=B
    for i,d in enumerate(ds,1):
        k=1+(i>1 and ds[1]==ds[2])
        x=max(0,(r[0]+r[i]+7)*(T+1)//B+1)
        y=(B-max(r)+5)*(T+1)//B+1
        for m,b in ((x,k),(y,1)):
            e=4*m+2*(isqrt(7*m*B)+1)+2
            U=min(U,isqrt(4*b*B*B//d)+e-T,isqrt(b*gcd(d,4)*B*B//d)+e)
    if L>U:return
    G=2*M*M+4*sum((h//v.m*v.u)**2 for v in V)+8*sum((h//x)**2 for x in F)-h*h
    L=max(L,G*B//(h*h))
    if L<=U:return L,U
def strip(x,f):
    while gcd(x,f)>1:x//=gcd(x,f)
    return x
def check(row,ss,c):
    ds,o,w,n,M,X,l,r=row
    K=Field(ds,o)
    a=K.adjugate(w)
    U=galois_units(K,w,a,n)
    L,disc=data(K,w,n,U)
    C=[[K.mul(u,z)[0]//(4*n)-M for z in K.orbit(a)] for u in U]
    t=gcd(*(K.mul(a,x)[0]//(4*n) for x in L))
    for h,V,F in ss:
        c['all']+=1
        if any((C[i][j]+sum(v.u*(h//v.m)*(v.r-2) for v in V if v.i not in (i,j)))%h for i in (1,2,3) for j in range(1,i+1)):continue
        c['unit']+=1
        cap=caps1(ds,M,h,V,F,r)
        if not cap:continue
        c['cap']+=1
        P=prod(F)*prod(v.m*v.m*v.v for v in V)
        M0=lcm(*F,*(v.m for v in V))
        N=n*h**4
        if t*M0%h or disc*P%N:continue
        c['disc']+=1
        L1=prod(ds[v.i-1] for v in V)
        split=bool(F and F[0]==F[1]) or len(V)==2 and V[0]==V[1]
        if not split:
            if disc*P%(N*L1) or P*N%(K.disc*L1) or isqrt(K.disc*n*L1*P)**2!=K.disc*n*L1*P:continue
        elif F:
            x=strip(K.disc*n*P*L1,F[0])
            if isqrt(x)**2!=x:continue
        c['square']+=1
        yield h,V,F,cap



@cache
def table():
    out=[]
    c=Counter()
    v=Counter()
    for K in fields():
        C=2*10**20
        S=300 if K.ds[2]>=100 else 4000 if K.ds[2]>=24 else 100000
        for row in basic(K,10**304,C,S,c):
            ss=list(collect(row))
            if not ss:continue
            c['scale']+=len(ss)
            items=list(lists(row,ss,v))
            if not items:continue
            L=list(check(row,items,c))
            if L:out.append((row,L))
    print('Quartic signed dimension rays, tests and scales',
          *(c[k] for k in ('rays','mode','shape','real','scale')))
    for key in ((1,True),(2,True),(2,False)):
        print('Supplementary quadratic pairs, common mode',*key,v['raw',key],v['int',key])
    print('Lists of signed lengths through the discriminant',
          *(c[k] for k in ('all','unit','cap','disc','square')))
    return out


if __name__ == '__main__':
    table()
