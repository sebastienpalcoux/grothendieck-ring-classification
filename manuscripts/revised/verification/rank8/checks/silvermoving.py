"""Positive quadratic pairs over Q(sqrt(2)). Fixed positions before the four-column test."""
from fractions import Fraction as Q
from signedfour import rows,data
from threefixed import single
from math import isqrt
from itertools import product

def moving():
    for i,k in product(range(1,9),range(2,151,2)):
        a,b,n,w,v=data(i,k,2)
        if a>500 or (500-a)**2<2*b*b or a%4 or w>=1:continue
        for g in range(7,24):
            x=Q(3,4)-Q(1,g)-w
            if x<=0 or x*x/2+2*v*v>Q(1,8):continue
            if not any(isqrt(z)**2==z for z in [g,2*g]):continue
            for A,D,_,_,t,e,cost in rows(i,k,2):
                for y in single(g):
                    z=Q(y,g)
                    q=1-z-t
                    if q*q/2+2*z*z+t*t>1 or q*q/x+cost+y*z>8:continue
                    if any((2*x+r*q)**2/2+2*(2*v+r*e)**2>Q(1,2) for r in (-1,1)):continue
                    yield i,k,A,D,g,y,x,t,q

def run():
    from highpu import coarse
    print("Two large pairs over Q(sqrt(2)), fixed moving pair:",list(moving()))
    lists=set()
    for c,fs,b in coarse(2,(8,),lower=6,last=42):
        if min(fs)<6 or fs.count(6)>1:continue
        if fs[0]==6 and all(f%3 for f in fs[1:]):continue
        if len(set(fs))==4:
            a=fs[0]*fs[1]*fs[2]*fs[3]
            if all(isqrt(t)**2!=t for t in (a,2*a)):continue
        if sum(Q(1,r) for r in fs)<=Q(1,2):continue
        lists.add(fs)
        if fs==(6,7,7,12):
            assert (b[0]-b[3])%3
        if fs==(7,7,8,8):
            assert b[2:]==(3,3)
    print("Without four or five:",sorted(lists))


if __name__=="__main__":
    run()
