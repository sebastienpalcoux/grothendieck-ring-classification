"""Two unbounded pairs over Q(sqrt(5)) and one fixed moving pair."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import isqrt

from golden import pairs, choices, root, data, LIMITS
from threefixed import single, static_data


def bound():
    for z in pairs(1200):
        w,d,_=data(z)
        if 5*max(0,Q(7,12)-w)**2+2*d*d>2:continue
        for t,e,r,_ in choices(z):
            if t*t>=1 or r>=8:continue
            gap=5-4*w-t-root((9-(4*d+e)**2)*Q(2,5))
            if gap>Q(5,2):continue
            if gap<Q(31,20):
                if z==(1,3):
                    assert gap>Q(3,2)
                else:
                    assert z==(2,10) and r==Q(36,5) and gap>Q(7,5)
            yield z,w,d,t,e,r,gap


def lists():
    for z,w,d,t,e,r,gap in bound():
        # For f>64 twice this one-position bound is below 7/5.
        for f in range(4,65):
            if f==5 or (f==4 and z==(1,3)):continue
            first=Q(4,f)+min(root((8-r)/f),root(Q(1,2)))
            if f==4:first=Q(3,2) if r<=7 else Q(1)
            if 2*(Q(4,f)+root((8-r)/f))<gap:break
            for g in range(max(6,f),4097):
                if gap>first+Q(4,g)+root(Q(8,g)):break
                x=1-w-Q(1,f)-Q(1,g)
                if 5*x*x+2*d*d>2 and x>0:break
                if x<=0:continue
                if f!=g:
                    if not any(isqrt(f*g*y)**2==f*g*y for y in (1,5)):continue
                    bs=product(single(f),single(g))
                else:
                    bs=static_data((f,g))
                for a,b in bs:
                    u=Q(a,f)
                    v=Q(b,g)
                    if u+v+Q(4,f)+Q(4,g)<gap:continue
                    q=1-t-u-v
                    if t*t+2*u*u+2*v*v>=1:continue
                    if q*q/2+t*t+2*u*u+2*v*v>1 or q*q/x+r+a*u+b*v>8:continue
                    if any(5*(h*x+q)**2+2*(h*d+e)**2>2*C*C for h,C in LIMITS):continue
                    yield z,t,e,f,g,a,b,x,q


def reduced(rows):
    for z,t,e,f,g,a,b,x,q in rows:
        i,k=z
        if f!=g:
            if f%4==2 or g%4==2:
                if f%4!=2 or g%4!=2 or Q(a-1,f)+Q(b-1,g):continue
            if not k%2 and i%3:
                assert Q(a-1,f)+Q(b-1,g)
                # Each nontrivial dyadic block consists of two positions.
                assert f==4
                if z==(1,4):
                    assert t==Q(1,2) and (a==2 or a==0 and (g,b) in ((16,8),(20,10)))
                elif z==(2,20):
                    assert (g,a,t,e)==(9,2,Q(3,5),0)
                else:
                    assert z in ((1,6),(2,10))
                continue
        yield z,t,e,f,g,a,b,x,q


def run():
    v=list(lists())
    print("One fixed moving pair. Scalar lists:",len(v))
    dyad=Counter(z for z,t,e,f,g,a,b,x,q in v if f!=g and not z[1]%2 and z[0]%3)
    assert dyad=={(1,4):63,(1,6):2,(2,10):6,(2,20):1}
    rows=list(reduced(v))
    print("After dyadic tests:",len(rows))
    out=Counter((z,f,g) for z,t,e,f,g,a,b,x,q in rows)
    for k in sorted(out):
        print(k,out[k])
    for z,t,e,f,g,a,b,x,q in rows:
        if f==g==6:continue
        if f==g==8:
            assert z in ((1,3),(1,4)) and a==3
        elif f==g==10:
            assert z==(1,3) and 3*(4*x+q)**2>8
        else:
            assert (f,g,a)==(4,9,2) and z in ((3,5),(3,7),(3,8))


if __name__=="__main__":
    run()
