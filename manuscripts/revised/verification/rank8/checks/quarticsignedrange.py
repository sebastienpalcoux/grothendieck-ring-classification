"""Ordinary unit tests below 10^400 after the signed trace dual."""
from quartic_field import (
    ONE, Field, fourier_num, galois_units, minus, rays, scale
)
from quarticlow import divisors, scale_test
from quarticsignednorm import M, bound, upper
from quarticsignedheight import BI, CY
from collections import Counter
from itertools import combinations, product
from fractions import Fraction as Q
from math import gcd, isqrt

bands=BI+CY


def Flist(K):
    for w,n in rays(K,1000,1000,1000):
        a=K.adjugate(w)
        if len(set(K.orbit(w)))<4:continue
        if any(K.sign(minus(w,g))<=0 for g in K.orbit(w)[1:]):continue
        lo=max(1,(a[0]*100+280*n-1)//(280*n))
        hi=a[0]*100//(172*n)
        for h in range(lo,hi+1):
            if K.sign(minus(scale(ONE,1000),scale(w,h)))<=0:break
            if n*h**4%K.disc:continue
            ratio=Q(a[0],4*n*h)
            t=1-ratio
            modes=tuple(Q(j,32*n*n*h*h) for j in fourier_num(K,a))
            if any(d*f>gcd(d,2) for d,f in zip(K.ds,modes)):continue
            # H=nh always works
            H=n*h
            yield t,h,w,H,modes


def gen(K,c,fl,P):
    ht=max((a[3] for a in fl),default=0)
    for w,n in rays(K,P,60,6000):
        c['rays']+=1
        if w[0]<10**12:continue
        a=K.adjugate(w)
        if a[0]<n:continue
        lo=max(1,(a[0]*100+228*n-1)//(228*n))
        hi=a[0]*100//(120*n)
        if w[0]*hi<4*10**20 or n*lo**4>P*60*60*6000:continue
        c['big']+=1
        f=fourier_num(K,a)
        if any(9*d*v>200*gcd(d,2)*a[0]**2 for d,v in zip(K.ds,f)):continue
        if any(K.sign(minus(w,g))<=0 for g in K.orbit(w)[1:]):continue
        if any(K.sign(minus(scale(ONE,6000),scale(g,lo)))<0 for g in K.orbit(w)[1:]):continue
        if sum(K.sign(minus(scale(ONE,60),scale(g,lo)))<0 for g in K.orbit(w)[1:])>1:continue
        c['fit']+=1
        U=galois_units(K,w,a,n)
        for i,j in ([(1,1)] if K.cyclic else combinations(K.axes,2)):
            G=scale_test(K,a,n,U,i,j)
            if G<lo:continue
            c['scale']+=1
            yield (w,n,a,lo,hi,G,i,j)
        if not fl:continue
        # H Tr(p Y) integral
        g=a[0]
        for i,j in product(range(1,4),repeat=2):
            g=gcd(g,K.mul(K.orbit(a)[i],U[j])[0])
            if ht*g<4*n*lo:break
        else:
            c['tryF']+=1
            for t,h0,F,H,m in fl:
                h=Q(a[0],4*n)/t
                if h.denominator!=1:continue
                h=int(h)
                if H*g%(4*n*h):continue
                if any(d*(x+Q(y,32*n*n*h*h))>gcd(d,2) for d,x,y in zip(K.ds,m,f)):continue
                c['F']+=1
                raise AssertionError((K.ds,h,w,h0,F))


def scaled(K,rows,c):
    for w,n,a,lo,hi,G,i,j in rows:
        for h in divisors(G):
            if not lo<=h<=hi:continue
            c['multiples']+=1
            if K.sign(minus(scale(w,h),scale(ONE,10**20)))<=0:continue
            N=n*h**4
            if N%K.disc or N%2:continue
            c['norm']+=1
            f=fourier_num(K,a)
            if any(d*v>32*gcd(d,2)*(n*h)**2 for d,v in zip(K.ds,f)):continue
            c['mode']+=1
            yield K.ds,w,n,a,h,i,j


def options(ds):
    for d in (5,8,12):
        if d not in ds:continue
        if ds==(5,12,60) and d==12:continue
        b,c=[g for g in ds if g!=d]
        yield d,b,c


def rule(ds,w,n,a,h,ii,jj):
    K=Field(ds)
    t=a[0]*M//(4*n*h)
    f=fourier_num(K,a)
    P={d:isqrt(v*M*M//(32*n*n*h*h)) for d,v in zip(ds,f)}
    for d,b,c in options(ds):
        A=P[d]
        if d==5 and t>upper(M*M//5)+2:continue
        q=max(M-2*t-3,2*t-M,6*t*t//M-7*t+2*M-8,4*t+M*M//(t+1)-4*M)
        if d==5 and q>upper(M*M//5)+2:continue
        if isqrt(d*M*M)*(t+q-2)+(2*d if d==5 else d)*A*A>2*M*M:continue
        J=(t+(A if a[ds.index(d)+1]>0 else -A))//2-1
        if J< M//50-2:continue
        Z=t*M//(upper(4*J*J+M*M+4*(t+2)*M)-2*J)-10
        if bound(b,Z)<P[b] or bound(c,Z)<P[c]:continue
        yield d,Q(a[0],4*n*h),A,J,Z,P[c]


def run():
    c=Counter()
    lengths=[]
    found=[]
    for ds in bands:
        K=Field(ds)
        fl=list(Flist(K))
        lengths.append(len(fl))
        for row in scaled(K,gen(K,c,fl,10**400),c):
            for z in rule(*row):
                found.append((row,z))
    print("Ordinary complementary orbits, counts",lengths)
    print("Ordinary dimension, bounded range",dict(sorted(c.items())))
    assert len(found)==2
    for (ds,w,n,a,h,i,j),(d,t,A,J,Z,C) in found:
        print("  ordinary mass and indices",ds,d,t,i,j)
        assert (i,j)==(1,3) and d==ds[0] and t<Q(35,100)
        # The two nontrivial ordinary pairs would both be necessary.
        # Bound the room for them at conductors d and c.
        T=t.numerator*M//t.denominator
        p=max(M-2*T-2,2*T-M)
        r=ds[2]
        u=2*M*M-isqrt(d*M*M)*(T+p-2)-(2*d if d==5 else d)*A*A
        v=2*M*M-isqrt(r*M*M)*Z-r*C*C
        assert u*1000<54*(2*d if d==5 else d)*M*M
        assert v*1000<3*r*M*M


if __name__=='__main__':
    run()
