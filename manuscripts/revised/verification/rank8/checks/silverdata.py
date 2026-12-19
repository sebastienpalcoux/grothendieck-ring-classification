"""Integral row tests for the signed order at discriminant eight."""
from fractions import Fraction as Q
from functools import lru_cache
from math import isqrt

from signedfour import data,mul,codegree
from signedone import root
from signedsmall import Small

f=Small(8)
C,T,B,M=f.C,f.T,f.B,f.M


def moving(Y,limit=50):
    # Restrict to w>1/limit if a positive limit is given.
    for i in range(1,len(T)):
        if f.big(i,1,Y):
            break
        step=f.H0[i]
        cap=min(2*Y//(C[i]*B[i]),limit*C[i]-1) if limit else 2*Y//(C[i]*B[i])
        for k in range(step,cap+1,step):
            if f.big(i,k,Y):
                break
            d=Q(T[i]-2,B[i]*k*k)
            if d<Q(1,2):
                yield i,k,Q(C[i],k),d


@lru_cache(1000)
def indicators(i,k,repeated=False):
    # For X=a+d sqrt2 at F, output Q_F, epsilon_F/sqrt2,
    # Tr(X^2/F), delta_F/sqrt2 after a,d.
    x,b,n,w,v=data(i,k,2)
    out=[]
    h=isqrt(16*x)
    rad=isqrt(2*n//x)+2
    for a in range(-2*(h//2),h+1,2):
        if not repeated and (x%4 or (a-x//2)%2):
            continue
        mid=b*a//x
        for d in range(mid-rad,mid+rad+1):
            if not repeated and (d-x//4)%2:
                continue
            A,D=mul((a,d),(x,-b),2)
            cost=Q(2*(a*A+2*d*D),n)
            if cost>8:
                continue
            q,e=Q(2*A,n),Q(-2*D,n)
            if abs(q)>1 or 4*(v+abs(e))**2>=1:
                continue
            if n%16==8 and q!=w:
                continue
            out.append((a,d,q,e,cost,v))
    return out


def upper_inverse(i,k):
    w=Q(C[i],k)
    h=Q(T[i]-2,B[i]*k*k)
    return (w-root(h,False))/2


def order(x,y):
    # Exact comparison x0 + x1 sqrt2 <= y0 + y1 sqrt2.
    a,b=y[0]-x[0],y[1]-x[1]
    if b>=0:
        return a>=0 or 2*b*b>=a*a
    return a>=0 and a*a>=2*b*b


def primitive(n):
    # Remove all factors at which u has smaller order than 2n.
    from signedone import divs
    from math import gcd
    h=C[n]
    for d in divs(2*n)[:-1]:
        while gcd(h,T[d]-2)>1:
            h//=gcd(h,T[d]-2)
    return h
