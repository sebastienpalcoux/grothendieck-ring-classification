"""Two pairs of conjugate characters at rational lengths."""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import isqrt
from quarticfour import (high, ds, cyclic, indicators, ordp, factors,
                         oddpart, prices, split)
from quarticrat import upper
from quarticconjugate import fundamental


def square(n):
    return isqrt(n)**2==n


@cache
def quadratic_rows(f):
    out=[]
    for d in range(-f,f+1):
        if not fundamental(d) or 2*f%d:continue
        if d<0:
            if f%d:continue
            n=f//-d
            if not any(square(n-u*u) for u in range(isqrt(n)+1)):continue
        out.append(d)
    return out


def square_at(u,l):
    e=ordp(u,l)
    return e%2==0 and pow(u//l**e,(l-1)//2,l)==1


@cache
def averages(f,d):
    return tuple(a for a in indicators(f,2) if d%4 or (a-f)%4==0)


def rows():
    for f in range(8,14):
        cap=F(2,5) if f==8 else F(4,7)
        for g in range(f,40):
            s=1-F(2,f)-F(2,g)
            if s>=F(69975,10**5):break
            for p in high():
                if s>upper(p,cap):continue
                for d,e in product(quadratic_rows(f),quadratic_rows(g)):
                    if g==f and e<d:continue
                    if not square((f//-d if d<0 else 1)*(g//-e if e<0 else 1)):
                        continue
                    a=cyclic(p)
                    if a%oddpart(abs(d*e)):continue
                    if any(not square_at(abs(a*d*e),l)
                           for l in factors(f*g) if l!=2):continue
                    for u,v in product(averages(f,d),averages(g,e)):
                        q=1-F(u,f)-F(v,g)
                        t=1+q-2*s
                        if t<0 or q>1:continue
                        if t==0 and (f&(f-1) or g&(g-1)):continue
                        if t*(3-t)<2*(F(u-4,f)**2+F(v-4,g)**2):continue
                        if q*q+2*(F(u,f)**2+F(v,g)**2)>1:continue
                        if q*q/s+F(u*u,2*f)+F(v*v,2*g)>8:continue
                        r=max(s+(q-1)/2,5*s-2*q-2)
                        if f*g%3:r=max(r,s)
                        if prices(p,s,q,r,cap):
                            yield (f,g),(d,e),p,(u,v)


def run():
    a=list(rows())
    print("Two quadratic orbits with rational lengths",
          sorted(Counter(n for n,d,p,w in a).items()))
    b=sorted(set((n,ds(p),w) for n,d,p,w in a if n!=(8,8)))
    print("  different lengths",b)
    assert b==[((8,12),(5,8,40),(4,0)), ((8,12),(8,12,24),(4,0)),
               ((8,16),(5,15,15),(4,4))]
    assert all(all(i%4==0 for i in d) for n,d,p,w in a)
    assert all(d==(-4,-4) or tuple(map(abs,d))==(8,8)
               for n,d,p,w in a if n==(8,8))
    b=sorted(set(ds(p) for n,d,p,w in a if n==(8,8) and split(p)))
    print("  four eights and a split quadratic subfield at two",b)
    assert len(b)==9 and [r for r in b if any(t%8==0 for t in r)]==[(8,17,136)]
    assert all(w!=(0,0) for n,d,p,w in a if n==(8,8))


if __name__=="__main__":run()
