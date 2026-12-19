"""Trace and local tests before cubic descent."""
from math import gcd, isqrt

from cubic import Cubic, divisors


def small31():
    for a in range(4,13):
        for b in range(1,a*a//3+1):
            for m in range(1,a**3//27+1):
                v = a*a*b*b-4*b**3-4*a**3*m-27*m*m+18*a*b*m
                if v>0 and isqrt(v)**2==v and isqrt(v)%31==0:
                    if a**3%m==0 and b**3%(m*m)==0:
                        yield a,b,m


def rationalpair(c,E,W,M,T):
    # T = N(W). 1/f + 1/g is the remaining reciprocal mass.
    v = E-3-(E//M)*Cubic(c).tr(W)
    for f in divisors(E):
        if f<4 or f==5 or not E//f<v<=2*(E//f):
            continue
        if E%(v-E//f):
            continue
        g = E//(v-E//f)
        if g==5 or (f%4==2)!=(g%4==2):
            continue
        a = E*M*T*f*g
        if (f!=g or f%4==2) and isqrt(a)**2!=a:
            continue
        yield f,g


def rational():
    for c in (7,9,13,19):
        K = Cubic(c)
        for E in range(2*c,119,2*c):
            for W,R,S,T,g in K.shapes(7):
                for M in divisors(gcd(g,E)):
                    if M<=R or M**3%(T*c*c) or M**3<4*T*c*c:
                        continue
                    if c*(R*R-3*S)>M*M:
                        continue
                    for f,h in rationalpair(c,E,W,M,T):
                        yield c,E,W,M,f,h


def run():
    assert not list(small31())
    rows = list(rational())
    assert rows==[(7,28,(0,0,1),7,7,28),(7,84,(1,4,4),28,7,7)]
    print("Signed cubic, conductor 31 triples, rational E spectra",0,rows)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    run()
