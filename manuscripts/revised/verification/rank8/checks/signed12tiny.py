"""The small-t bound when two supplementary signed pairs move at twelve."""
from fractions import Fraction as Q
from itertools import product
from math import isqrt

from highpu import fundamental as disc
from signed12four import f, B, T, C, indicators
from signedone import root
from signedtwelve import values, square


def possible(g,h,par=None):
    if g<h:
        return (par!=1 and square(3*g*h)) or (par!=0 and square(2*g*h))
    return any(((par!=1 and square(3*abs(d))) or (par!=0 and square(2*abs(d))))
               for d in range(-g,g+1) if abs(d)>1 and disc(d) and 2*g%d==0)


def fixed(H):
    for g in range(4,91,2):
        if g==6:
            continue
        for h in range(g,91,2):
            if h==6 or not possible(g,h):
                continue
            x=1-Q(1,g)-Q(1,h)
            for a,b in product(values(g,g==h),values(h,g==h)):
                if g==h and a!=b:
                    continue
                u,v=Q(a,g),Q(b,h)
                r=1-u-v
                p=8-a*u-b*v
                if r*r>p*x or 2*(u*u+v*v)+r*r/3>1:
                    continue
                R=H-2*((u+Q(2,g)-Q(1,2))**2+(v+Q(2,h)-Q(1,2))**2)
                if R>=0 and abs(2*x+r-2)<=root(2*R)+H/4:
                    yield g,h,a,b,x,r,p,R


def moving(Y):
    for i in range(1,len(T)):
        if f.big(i,1,Y):
            break
        for k in range(f.H0[i],50*C[i],f.H0[i]):
            if f.big(i,k,Y):
                break
            d=Q(T[i]-2,B[i]*k*k)
            if d<Q(1,3) and (i,k)!=(1,2):
                yield i,k,Q(C[i],k),d


def tiny():
    t=Q(1,50000)
    H=4*(3*t+root(7*t))
    assert H<Q(48,1000)
    L=list(fixed(H))
    for i,k,w,d in moving(30000):
        if 2*w+root(8*w)+root(H)<1:
            continue
        for g,h,a,b,x,r,p,R in L:
            y=x-w
            assert y>t
            v=min(Q(2,B[i]*k*C[i]),2*(y.denominator*t)**2/(y-t))
            if d+max(0,y-t-2*v)**2>=Q(1,3) or 2*w+root(p*w)+root(R)<1:
                continue
            rep=(0<x-2*w<=t)
            for A,D,q,e,c,z in indicators(i,k,rep):
                s=R-(q+2*w-1)**2
                if s<0 or p<c or abs(r-q+2*y-1)>root(s)+H/4:
                    continue
                if (r-q)**2>y*(p-c):
                    continue
                err=t+2*v+root((t+4*v)*(p-c))
                O=min((Q(1,3)-3*(z+sg*e)**2-max(0,abs(y+sg*(r-q))-err)**2)/2
                      for sg in (-1,1))
                if O>0:
                    yield g,h,a,b,i,k,A,D,y-t,O


def run():
    L=list(tiny())
    print("Twelve, two supplementary, small t",len(L))
    print(sorted(set((g,h,i,k) for g,h,a,b,i,k,*_ in L)))
    print("  upper O below .022, lower J-mass above .45")
    assert all(O<Q(22,1000) and y>Q(45,100) for *_,y,O in L)


if __name__=="__main__":
    run()
