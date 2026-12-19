"""All signed formal codegrees irrational at discriminant five."""
from fractions import Fraction as Q
from itertools import product
from math import isqrt

from golden import (chars, conj, data, degree, lengths, mul, root,
                    square_cost, unit)


def indicators(pair):
    j,k=pair
    w,e,_=data(pair)
    if k%2:
        return [(w,-e,square_cost(w,e,w,-e),None)]
    a,b=unit(-(j//2))
    l,r,_=lengths(j,k)

    def interval(x,t):
        if t<x*x:return []
        h=isqrt(7*(t-x*x))
        return range(x-h+(x-h-t)%2,x+h+1,2)

    A,B=mul(unit(j//2),conj(degree(j,1)))
    M=k*(5 if j%2 else 1)
    result=[]
    for i,v in product(interval(a,l),interval(b,r)):
        x,y=mul((i,v),(A,B))
        if (2*x+y)**2>=M*M or 25*y*y>M*M:continue
        c,d=Q(2*x+y,M),Q(-5*y,M)
        if any((h*e+d)**2>C*C for h,C in ((1,2),(2,3))):continue
        cost=square_cost(w,e,c,d)
        if cost<=8:
            result.append((c,d,cost,(i,v)))
    return result


def initial():
    for k in range(2,6):
        I=(1,k)
        w,e,_=data(I)
        for j in range(2,15):
            a,b=chars(j)
            for m in range(b+1,7*a):
                if j%2==0 and m%5 or k%2 and m%2:continue
                L=(j,m)
                z,d,inv=data(L)
                y=1-w-z
                if y<=0 or y>=Q(342,1000):continue
                if e*e+d*d+5*y*y/2>1:continue
                O=max((y/Q(764,1000))**2,Q(1,28))
                if O>Q(1,5):continue
                for q,ep,cst,ip in indicators(I):
                    R=8-cst
                    if 40*O+(2*e+ep)**2>9:continue
                    bound=root(3*(9-40*O-(2*e+ep)**2)/5)
                    if 3-2*w-q>bound+4*inv+2*root(R*inv):continue
                    yield I,L,O,y,(q,ep,cst,ip)


def tests():
    for I,L,O,y,(q,ep,cst,ip) in initial():
        w,e,_=data(I)
        z,d,_=data(L)
        for t,dp,cost,jp in indicators(L):
            U=1-q-t
            if cst+cost+U*U/y>8 or q*q+t*t+U*U/2>1:continue
            if ep*ep+dp*dp+5*U*U/2>1:continue
            upper=min((C*C-(h*e+ep)**2-(h*d+dp)**2-
                       5*(h*y+U)**2/2)/(10*h*h) for h,C in ((1,2),(2,3)))
            if O<=upper:yield I,L,ip,jp,t,upper


def run():
    rows=list(tests())
    print("Four signed pairs at five:",len(rows))
    for I,L,ip,jp,t,upper in rows:
        print(I,L,ip,jp,t,upper)


if __name__=="__main__":
    run()
