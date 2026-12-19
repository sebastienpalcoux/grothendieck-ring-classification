"""Two quartic orbits in the spherical center."""
from quartic_field import (ONE, Field, Dimension, EXTRA, scale, minus, divide,
                           rays, fourier_num, square_root)
from fractions import Fraction as Q
from math import isqrt,prod
from quartic import conductors,root
from collections import defaultdict,Counter
from functools import cache

@cache
def H(d,t,l):
    if d%2==0:
        n=max(l,2)**2
    elif t==2:
        n=l*l+1
    elif t==1:
        n=max((l-1)**2,(l/2+1)**2)
    else:
        n=(l+1)**2
    return root(Q(2,d)*n)
def hs(ds,l):
    a,b,c=ds
    return sum(H(d,(2 if a%8==5 else int(b==17)) if j and b==c
                  else int(d%8==5),l) for j,d in enumerate(ds))
def M0(ds,mul=1):
    def possible(r):
        if not r:return True
        if 1>sum(root(Q(2,d)) for d in ds)+8*Q(1,r):return False
        return all(l+1<=hs(ds,l)+8*l/r+16*root(Q(1,r)) for l in
                   [Q(2),Q(27,10),Q(3),Q(4)])
    a,b=0,21153
    r=isqrt(isqrt(mul*prod(ds)))
    assert r<b
    if not possible(r):return 0
    assert not possible(b),ds
    while b-a>1:
        v=(a+b)//2
        if possible(v):a=v
        else:b=v
    return b

def case(ds):
    a,b,c=ds
    return ((a,b) not in ((40,80),)) and (b!=c or a in (5,8) or (a,b) in EXTRA)
def fields():
    for ds in conductors():
        m=M0(ds,5)
        if not m or prod(ds)*5>16*m**3:continue
        assert case(ds), ds
        yield Field(ds),m
def atmost(K,a,U):
    return K.sign(minus(scale(ONE,U),a))>=0
def init(K,nmax,W,V):
    for w,n in rays(K,W,V,V):
        if n>nmax or any(K.sign(minus(w,g))<0 for g in K.orbit(w)[1:]):
            continue
        if not atmost(K,w,W):continue
        yield w,n
def small(K,M):
    R=defaultdict(list)
    for w,n in init(K,16*M**3,M,M):
        adj=K.adjugate(w)
        r=Q(adj[0],4*n)
        if 4*r<1:continue
        for h in range(int(r)+1,int(4*r)+1):
            N=n*h**4
            if N<5*K.disc or N%K.disc or N%2:continue
            if not atmost(K,scale(w,h),M):break
            t=r/h
            if any(d*bes>32*n*n*h*h for d,bes in zip(K.ds,fourier_num(K,adj))):continue
            for l in range(1,h+1):
                if h%l==0:R[(1-t)*l].append((l,scale(w,h),N))
    return R
def big(K,M):
    R=small(K,M)
    if not R:return
    Nmax=max(N for L in R.values() for l,e,N in L)
    for w,n in init(K,Nmax,Nmax,Nmax):
        if not all(K.sign(minus(w,g))>0 for g in K.orbit(w)[1:]):continue
        adj=K.adjugate(w)
        r=Q(adj[0],4*n)
        if r not in R:continue
        for l,e,N in R[r]:
            D=scale(w,l)
            h=n*l**4
            if h<5*K.disc or h%K.disc or h%2 or N%h or not square_root(N//h):continue
            if K.sign(minus(D,e))<=0:continue
            a=K.mul(e,adj)
            if any(i%(l*n) for i in a):continue
            alpha=divide(a,l*n)
            if not K.integral(alpha) or any(K.sign(minus(g,alpha))<=0 for g in K.orbit(alpha)[1:]):continue
            yield D,e,l,h,N

def run():
    F=list(fields())
    A=len(F),sum(K.cyclic for K,M in F),max(M for K,M in F)
    print("Two quartic orbits, fields, cyclic, bound",*A)
    C=Counter()
    R=[]
    assert A==(71,18,21153)
    for K,M in F:
        for D,e,l,h,N in big(K,M):
            C[K.ds]+=1
            d=Dimension(K,D,h)
            f=Dimension(K,e,N)
            if any((b+c)*a>1 for a,b,c in zip(K.ds,d.squares,f.squares)):
                continue
            t=d.trace(K.mul(d.units[1],d.units[1]))
            t+=f.trace(K.mul(f.units[1],f.units[1]))
            R.append((K.ds,d.s,f.s,t))
            assert t.denominator>1
    print("  scales before the joint projection",sorted(C.items()),sum(C.values()))
    print("  remaining",R)
    assert sum(C.values())==280
    assert R==[((5,15,15),Q(37,50),Q(13,50),Q(1100013,10))]

if __name__=='__main__':
    run()
