"""Upper range of the two quartic dimension orbits.

The calculation in a cyclic field needs only the relative unit R=D/jD.
In a biquadratic field the three quadratic ratios suffice.
"""
from bisect import bisect_left, bisect_right
from collections import Counter
from functools import lru_cache
from math import gcd
from quartic_field import (
    ONE, Field, conjugate, minus, plus, relative_generator, rotate
)

BI = [(8,12,24), (5,8,40), (5,12,60)]
CY = [(8,16,16), (5,15,15), (5,20,20), (5,40,40)]
M = 6000
HEIGHT = 10**11300


def terms(d):
    # All s=(a+b sqrt(d))/2 up to the indicated height.
    T,Y = {5:(3,1), 8:(6,2), 12:(4,1), 24:(10,2),
           40:(38,6), 60:(8,1)}[d]
    a,b = T,Y
    while a*a <= 4*HEIGHT*M:
        if a*a >= 10**400//(M*M):
            yield a,b
        a,b = (a*T+d*b*Y)//2, (a*Y+b*T)//2


def biquadratic(ds):
    # Pairwise gcd values are often needed in several triples.
    A,B,C = [list(terms(d)) for d in ds]
    def cross(X,Y):
        @lru_cache(1024)
        def common(i,j):
            return gcd(X[i][1],Y[j][1])
        return common
    g,h,k = cross(A,B),cross(A,C),cross(B,C)
    b = [z[0] for z in B]
    c = [z[0] for z in C]
    count = 0
    for i,(a,_) in enumerate(A):
        for j in range(bisect_left(b,a//M),bisect_right(b,a*M)):
            for l in range(bisect_left(c,max(a,b[j])//M),
                           bisect_right(c,min(a,b[j])*M)):
                p,q,r = sorted((a,b[j],c[l]))
                if q > 60*p:
                    continue
                count += 1
                G = g(i,j)*h(i,l)*k(j,l)
                assert r > 10**59*G**4
    print('Large ordinary dimension, quadratic units',ds,count,flush=True)


def logarithm(K,u):
    # Outward integer bounds for 8192 log_2(u).
    if K.sign(minus(u,ONE)) < 0:
        a,b = logarithm(K,conjugate(u))
        return -b,-a
    for _ in range(13):
        u = K.mul(u,u)
    t = K.floor_quadratic(plus(u,conjugate(u))).bit_length()-1
    return t-1,t+1


def relative(K):
    u = relative_generator(K.ds)
    L = K.floor_quadratic(plus(u,conjugate(u)))-1
    assert L >= 2
    v = 1
    bound = 0
    while v*L <= HEIGHT*M:
        v *= L
        bound += 1
    a,A = logarithm(K,u)
    b,B = logarithm(K,rotate(u))
    assert a>0 and a>=max(-b,B)
    rmax = 8192*M.bit_length()
    ymin = 8192*((10**400//M).bit_length()-1)
    ymax = 8192*HEIGHT.bit_length()
    p,q,j = ONE,rotate(u),0
    for i in range(bound+1):
        lo,hi = i*b-rmax,i*B+rmax
        kmin = max(-bound,min(lo//a,lo//A))
        kmax = min(bound,max(hi//a,hi//A))
        for k in range(kmin,kmax+1):
            if i*A+max(k*b,k*B)<ymin or i*a+min(k*b,k*B)>ymax:
                continue
            while j < k:
                p=K.mul(p,q)
                j+=1
            while j > k:
                p=K.mul(p,conjugate(q))
                j-=1
            yield p
        p = K.mul(p,u)


def cyclic(ds):
    count = 0
    for R in relative(Field(ds)):
        count += 1
        g = gcd(R[2],R[3])
        assert R[0] > 10**160*g**16
    print('Large ordinary dimension, relative units',ds,count,flush=True)


def run():
    for ds in BI:
        biquadratic(ds)
    for ds in CY:
        cyclic(ds)


if __name__=='__main__':
    run()
