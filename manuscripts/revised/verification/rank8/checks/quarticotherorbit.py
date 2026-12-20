"""One further orbit of four labels with two unequal repeated quadratic lengths."""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from math import isqrt
from quartic_field import quadratic_rays
from quarticfour import TWO, H2, ds, high, root, windows
from quarticlarger import indices

EPS = F(1, 10**7)


def lengths(d):
    for v,X,Y,r in quadratic_rays(d,2000,1):
        if not Y:
            continue
        for m in range(1,min(4000//X,20*X//(3*v))+1):
            T,U,N = m*X,m*Y,m*m*v
            if (4000-T)**2 < d*U*U or 8*T > 3*N:
                continue
            if N*N < 4*d*d*U*U or T%d or N%d:
                continue
            if (T+(d%2)*(T//d-2*U))%4:
                continue
            yield d,v,X,Y,m


def evaluations(A):
    d,v,X,Y,m = A
    T,U,N = m*X,m*Y,m*m*v
    s = 1-2*F(T,N)
    for a in range(-isqrt(4*T),isqrt(4*T)+1):
        for j in range(-isqrt(4*T//d),isqrt(4*T//d)+1):
            if (a-(d%2)*j)%2:
                continue
            w,u = a*a+d*j*j-2*T,2*a*j-2*U
            if u%4 or (w-u*(d%2))%8:
                continue
            if N%2:
                target = (2,0) if d%8==1 else ((X*X-2*v)//v,X*Y//v)
                if (a,j)!=target:
                    continue
            E = F(T*(a*a+d*j*j)-2*d*U*a*j,4*N)
            y,g = F(a*T-d*U*j,2*N),F(a*U-j*T,2*N)
            Q = 1-2*y
            if 2*E+Q*Q/s>8 or Q*Q+4*y*y>1:
                continue
            if Q<max(2*s-1,1-2*s,4*s-4+1/s):
                continue
            yield a,j,y,g


@cache
def price(p,i,l,n):
    return H2(p[i],l,n),EPS+sum(root(H2(c,l,n)) for j,c in enumerate(p) if i!=j)


def passes(A,J,p,i):
    d,v,X,Y,m = A
    a,j,y,g = J
    x,w = F(X,m*v),F(Y,m*v)
    s,Q = 1-2*x,1-2*y
    for l,n in TWO+[(2,-1)]:
        h,cost = price(p,i,l,n)
        h -= 4*d*(l*w+n*g)**2
        if h<0 or cost+root(h)<abs(l*s+n*Q):
            return False
    L = s*s+4*x*x
    R = max(s+(Q-1)/2,5*s-2-2*Q,4*L-s-Q-1,12*L-5*s-3*Q-3)
    if v*m%3:
        R = max(R,s)
    return all(l*s+n*Q+R<=cost+F(4,7)+EPS for l,n,cost in windows(p)[1])


def run():
    fields = high()
    choices = [(p,i) for p in fields for i in indices(p)]
    rays = [A for d in sorted({p[i][0] for p,i in choices}) for A in lengths(d)]
    ev = [(A,J) for A in rays for J in evaluations(A)]
    rows = [(A,J[:2],ds(p)) for A,J in ev for p,i in choices
            if p[i][0]==A[0] and passes(A,J,p,i)]
    print('Repeated quadratic pair on a quartic orbit',len(rays),len(ev),len(rows))
    print('  profiles per repeated pair',sorted(Counter(A for A,J,p in rows).items()))
    assert (len(rays),len(ev),len(rows))==(54,886,31)
    for (d,v,X,Y,m),I,ks in rows:
        if (d,v,X,Y)==(5,5,5,1):
            assert (m==3 and I==(3,1)) or (m in (4,6) and I in [(4,0),(6,2)])
        elif (d,v,X,Y)==(8,2,4,1):
            assert I==(8,2) and (m==10 or (m==8 and ks==(8,16,16)))
        elif (d,v,X,Y)==(5,1,3,1):
            assert m==15 and I==(7,3) and ks in [(5,8,40),(5,15,15)]
        else:
            assert (d,v,X,Y,m)==(12,6,6,1,4) and I==(6,1) and ks==(8,12,24)


if __name__=='__main__':
    run()
