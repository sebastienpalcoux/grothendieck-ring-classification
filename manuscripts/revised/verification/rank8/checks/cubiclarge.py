"""Indicator bounds for the two large signed cubic orbits."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product

from integral import factors


def evaluations(f):
    if f%2:
        return (1,)
    if f==4:
        return (0,)
    return tuple(a for a in range(-f,f+1,2) if 3*a*a<=f*f and a*a<=8*f)


def scalar(c):
    for f in range(4,14):
        if f==5:
            continue
        for g in range(f,113):
            if g==5 or (f%4==2)!=(g%4==2):
                continue
            T = 1-Q(1,f)-Q(1,g)
            if c*(T-Q(1,10**6))**2>5:
                continue
            for a,b in product(evaluations(f),evaluations(g)):
                if f==g and a>b:
                    continue
                Y = 1-Q(a,f)-Q(b,g)
                if f%4==2 and Y!=T:
                    continue
                if 3*(Q(a*a,f*f)+Q(b*b,g*g))+Y*Y/2>1:
                    continue
                if Q(a*a,f)+Q(b*b,g)+Y*Y/T>8:
                    continue
                if any(c*max(0,i*T+Y-Q(1,5000))**2>5*(i*i+i+1)
                       for i in range(7)):
                    continue
                yield f,g,a,b


def local(c,f,g,a,b):
    # A rational factor of exponent one at an inert prime
    # can pair only with the other rational factor.
    if f==g and a==b:
        return True
    for u,v in ((f,g),(g,f)):
        for p,e in factors(u):
            if e!=1 or c%p==0 or pow(p,(6 if c==9 else c-1)//3,c)==1:
                continue
            if (u+v)%(p*p):
                return False
    return True


def run():
    for c in (7,9,13,19):
        rows = list(scalar(c))
        loc = [r for r in rows if local(c,*r)]
        equal = [r for r in loc if r[2]*r[1]+r[3]*r[0]==r[0]+r[1]]
        print("Large signed orbits",c,len(rows),len(loc),equal)
        if c==7:
            print("Large orbits at seven",sorted(Counter((f,g) for f,g,a,b in loc).items()))
        else:
            print("Large orbits, other conductors",loc)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    run()
