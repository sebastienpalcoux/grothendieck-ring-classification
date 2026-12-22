"""Positive quartic case, bounded dimension. The four supplementary codegrees.

Coordinates and conjugates are those of quartic_field.py. The only
initial lists are the conductor triples and the certified unit bases.
"""
from collections import Counter, defaultdict, namedtuple
from fractions import Fraction as Q
from functools import cache
from itertools import combinations
from math import gcd, isqrt, prod
from bisect import bisect_left, bisect_right

from quarticbound import fields, viable, hsum
from quarticdouble import atmost
from quartic_field import (ONE, Dimension, scale, plus, minus, divide, rays,
                           quadratic_rays, fourier_num, galois_units)
from quartic import root

HEIGHT = 10**200


def scale_test(K,adj,n,U,i,j):
    """Trace divisibility for an assumed list of fixing involutions."""
    a=K.orbit(adj)
    if i==j:
        b,c=[l for l in (1,2,3) if l!=i]
        V=[minus(a[i],a[0]),minus(a[b],a[c])]
    else:
        k=6-i-j
        V=[minus(plus(a[0],a[k]),plus(a[i],a[j])),
           K.mul(minus(a[i],a[0]),minus(U[j],ONE))]
    g=gcd(*(w[0] for w in V))
    if g and (g%(4*n) or g<=adj[0]):
        return 0
    for u in U[1:]:
        v=list(V)
        for _ in range(3):
            v=[K.mul(b,u) for b in v]
            V+=v
            for w in v:
                g=gcd(g,w[0])
                if g and (g%(4*n) or g<=adj[0]):
                    return 0
    assert g
    return g//(4*n)


def scales(K,w,n,P):
    adj=K.adjugate(w)
    if adj[0]<n:
        return
    f=fourier_num(K,adj)
    if any(d*v>32*adj[0]**2 for d,v in zip(K.ds,f)):
        return
    if any(K.sign(minus(w,g))<=0 for g in K.orbit(w)[1:]):
        return
    lo,hi=adj[0]//(4*n)+1,adj[0]//n

    def fits(h):
        return (atmost(K,scale(w,h),P) and
                all(atmost(K,scale(v,h),4000) for v in K.orbit(w)[1:]))
    if n*lo**4>P*4000**3 or not fits(lo):
        return
    U=galois_units(K,w,adj,n)
    for u in U[1:]:
        if K.sign(minus(u,scale(ONE,2)))<=0:
            return
        if any(K.sign(minus(u,g))<=0 for g in K.orbit(u)[1:]):
            return
    found=defaultdict(list)
    for i,j in ([(1,1)] if K.cyclic else combinations(K.axes,2)):
        g=scale_test(K,adj,n,U,i,j)
        if g<lo:
            continue
        if hi<=g//lo:
            H=(h for h in range(lo,hi+1) if g%h==0)
        else:
            H=(g//k for k in range((g+hi-1)//hi,g//lo+1) if g%k==0)
        for h in H:
            N=n*h**4
            if N<5*K.disc or N%K.disc or N%2:
                continue
            if any(d*v>32*(n*h)**2 for d,v in zip(K.ds,f)):
                continue
            if fits(h):
                found[h].append((i,j))
    for h,axes in found.items():
        yield Dimension(K,scale(w,h),n*h**4),h,axes


def moments(D,L):
    s=D.s
    if 2*L>1+s:
        return False
    q=max(abs(2*s-1),3*L-s-1,4*s-3+2*(1-s)**2/(1-L))
    if q>1:
        return False
    # D is at least its mean w[0]/16.
    return all(l*s+q<=hsum(D.K.ds,l)+Q(16*(l+1),D.w[0])
               +4*root(Q(112,D.w[0])) for l in (2,3,4,5))


@cache
def divisors(n):
    out=[1]
    p=2
    while p*p<=n:
        if n%p==0:
            start=out[:]
            m=1
            while n%p==0:
                n//=p
                m*=p
                out.extend(v*m for v in start)
        p+=1
    if n>1:
        out+=[n*u for u in out]
    return sorted(out)


# One pair m*(X +- Y sqrt(d))/2, with primitive norm v, reciprocal
# mass u/m and ratio trace r. The fixing involution has index i.
Pair=namedtuple('Pair','i m v u r X Y')


def pair_values(K,z):
    for sign in (-1,1):
        a=[8*z.X*z.m,0,0,0]
        # At conductor 80 over Q(sqrt(10)), the field basis uses sqrt(10).
        a[z.i]=8*z.Y*z.m*sign*(2 if K.ds==(40,80,80) else 1)
        yield tuple(a)


def moving(D,h,i,low,high,other=0):
    """Scaled mass between low and high. When the two quadratic
    fields differ, only this pair moves under the other involution."""
    K=D.K
    d=K.ds[i-1]
    U=divisors(h)
    if other:
        b=D.units[other]
        val=(D.trace(K.mul(b,b))-D.s)*h
        if val.denominator>1:
            return
        t=int(val)
    for n,x,y,r in quadratic_rays(d,isqrt(D.n)+2,1):
        if not y:
            continue
        assert x%n==0 and y>0
        u=x//n
        if other and t%gcd((r-2)*u,h):
            continue
        # k=h/m divides h and low <= u*k <= high.
        a=bisect_left(U,(low+u-1)//u)
        b=bisect_right(U,high//u)
        s=D.squares[i-1]
        for k in U[a:b]:
            if other and (t+(r-2)*u*k)%h:
                continue
            m=h//k
            if (2*d*(x*x-4*n)*s.denominator>
                    (s.denominator-d*s.numerator)*m*m*n*n):
                continue
            yield Pair(i,m,n,u,r,x,y)


def fixed(h,t,k,start=4):
    """Nondecreasing divisors f >= start with sum of h/f equal to t."""
    if t<=0:
        return
    if k==1:
        if h%t==0 and h//t>=start:
            yield (h//t,)
        return
    U=divisors(h)
    for f in U[bisect_right(U,h//t):bisect_right(U,h*k//t)]:
        if f>=start:
            for L in fixed(h,t-h//f,k-1,f):
                yield (f,)+L


def choices(D,h,axes):
    K=D.K
    t=(1-D.s)*h
    if t.denominator>1:
        return
    t=int(t)
    A=[i for i in K.axes if scale_test(K,D.adj,D.n,D.units,i,i)]
    if len(A)==len(K.axes):
        for F in fixed(h,t,4):
            yield (),F
    for i in A:
        W=defaultdict(list)
        for v in moving(D,h,i,1,t-1):
            W[v.u*(h//v.m)].append(v)
        for a in W:
            for v in W[a]:
                for F in fixed(h,t-a,2):
                    yield (v,),F
                if 2*a<t:
                    continue
                for w in W.get(t-a,[]):
                    if 2*a==t and w>v:
                        continue
                    yield (v,w),()
    for i,j in axes:
        if i==j:
            continue
        for x,y in [(i,j),(j,i)]:
            low=(t+1)//2 if x==i else t//2+1
            for v in moving(D,h,x,low,t-1,y):
                a=t-v.u*(h//v.m)
                for w in moving(D,h,y,a,a,x):
                    yield tuple(sorted((v,w))),()


def test(D,V,F):
    K=D.K
    L=D.s**2+4*sum(Q(1,f*f) for f in F)+2*sum(Q(z.u,z.m)**2 for z in V)
    if not moments(D,L):
        return False
    for z in V:
        n=z.v*z.m*z.m
        for y in pair_values(K,z):
            x=K.mul(D.w,y)
            if any(t%n for t in x) or not K.integral(divide(x,n)):
                return False
    for i in K.axes:
        extra=sum(Q(2*(v.u*v.u*v.v-4),v.m*v.m*v.v) for v in V if v.i==i)
        if K.ds[i-1]*(D.squares[i-1]+extra)>1:
            return False
    for a in range(1,4):
        for b in range(1,a+1):
            t=D.trace(K.mul(D.units[a],D.units[b]))-D.s
            t+=sum(Q(v.u*(v.r-2),v.m) for v in V if v.i not in (a,b))
            if t.denominator>1:
                return False
    return True


def spectra(T):
    for K in fields():
        P=HEIGHT if viable(K.ds,Q(1,10**20)) else 10**20
        for w,n in rays(K,P,4000,4000):
            T['rays']+=1
            for D,h,axes in scales(K,w,n,P):
                T['scales']+=1
                if not moments(D,D.s**2+(1-D.s)**2):
                    continue
                T['moments']+=1
                for V,F in choices(D,h,axes):
                    if test(D,V,F):
                        T[len(V)]+=1
                        yield D,V,F
