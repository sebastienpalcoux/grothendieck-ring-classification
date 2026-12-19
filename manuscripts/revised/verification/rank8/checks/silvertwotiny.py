"""A lower bound for t at eight with two supplementary signed pairs."""
from fractions import Fraction as Q
from math import isqrt
from itertools import product
from signedone import root
from silverdata import B,C,T,f,indicators,moving

t0=Q(1,1200000)


def square(z):
    return isqrt(z)**2==z


def fixed(t,limit=52):
    H=4*(3*t+root(7*t))
    def values(g,h):
        if g%2:return (1,)
        k=min(isqrt(8*g),isqrt(g*g//2))
        A=range(-k,k+1) if g==h and g>=8 and g%4==0 else range(-2*(k//2),k+1,2)
        return [a for a in A if (2*(a+2)-g)**2*H.denominator<=2*g*g*H.numerator]
    for g in range(4,limit+1):
        for h in range(g,limit+1):
            if not square(g*h) and not square(2*g*h):
                continue
            x=1-Q(1,g)-Q(1,h)
            for a,b in product(values(g,h),values(h,g)):
                if g==h and (a<b or a!=b and (a%2 or b%2) and not g%2):
                    continue
                u,v=Q(a,g),Q(b,h)
                r=1-u-v
                p=8-a*u-b*v
                if r*r>p*x or 2*(u*u+v*v)+r*r/3>1:
                    continue
                R=H-2*((u+Q(2,g)-Q(1,2))**2+(v+Q(2,h)-Q(1,2))**2)
                if R>=0 and abs(2*x+r-2)<=root(2*R)+H/4:
                    yield g,h,a,b,x,r,p,R


def check(t=t0,Y=3000,Om=Q(6,100),cap=52):
    L=list(fixed(t,cap))
    H=4*(3*t+root(7*t))
    assert all(x+r-t-Q(4,Y)-root((t+Q(8,Y))*p)>Q(9,10)
               for g,h,a,b,x,r,p,R in L)
    for i,k,w,d in moving(Y,0):
        if 2*w+root(8*w)+root(H)<1:
            continue
        for g,h,a,b,x,r,p,R in L:
            y=x-w
            if y<=0:continue
            assert y>t
            v=min(Q(2,B[i]*k*C[i]),2*(y.denominator*t)**2/(y-t))
            if d+max(0,y-t-2*v)**2>=Q(1,2)-2*Om or 2*w+root(p*w)+root(R)<1:
                continue
            rep=(0<x-2*w<=t)
            for A,D,q,e,c,z in indicators(i,k,rep):
                s=R-(q+2*w-1)**2
                if s<0 or p<c or abs(r-q+2*y-1)>root(s)+H/4:
                    continue
                if (r-q)**2>y*(p-c):
                    continue
                err=t+2*v+root((t+4*v)*(p-c))
                O=min((Q(1,2)-2*(z+sg*e)**2-max(0,abs(y+sg*(r-q))-err)**2)/2
                      for sg in (-1,1))
                if O>Om:
                    yield g,h,a,b,i,k,A,D,y,O


def run():
    L=list(check())
    print("Eight, two supplementary, tiny t. Static choices, short records",len(list(fixed(t0))),len(L))
    assert all(i<=2 and k<=16 and y>=Q(7,16) and y.denominator<=96 and O<Q(111,1000)
               for g,h,a,b,i,k,A,D,y,O in L)
    assert all(not (2*3*5*7*11)**5%z for g,h,a,b,i,k,A,D,y,O in L for z in (g,h,k))


if __name__=="__main__":
    run()
