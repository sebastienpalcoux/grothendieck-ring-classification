"""Signed supplementary quadratic pairs at even quadratic discriminant."""

from fractions import Fraction as F
from math import isqrt, lcm
from itertools import product


def indices(d):
    for r in range(1,1200):
        h = isqrt(r*(r+4)//d)
        if d*h*h!=r*(r+4):
            continue
        c = max(i for i in range(1,isqrt(r+4)+1) if (r+4)%(i*i)==0)
        yield r,h,c,(r+4)//(c*c)


def entries(d,b,bound):
    m = d//4
    M = F(bound,1000)
    def upper(r):
        return F(isqrt(10**16*r.numerator//r.denominator)+1,10**8)
    assert (upper(F(363,b))+2*upper(F(181,lcm(b,d))))/13+F(1,5000)<M
    low = {8:F(565,1000),12:F(615,1000)}.get(d,F(5,7))
    for r,h,c,B in indices(d):
        for k in range(1,10*c):
            w = F(c,k)
            if w<=F(101,1000) or w>1-low:
                continue
            n = B*k*k
            if n<36 or B*c*k%d or h*k%(2*c):
                continue
            p,z = B*c*k//2,h*k//c
            assert p*p-m*z*z==n
            if p>=1200 or (1200-p)**2<=z*z*m:
                continue
            t,e = 1-w,F(2*z,n)
            if 3*d*m*e*e>4:
                continue
            A,G = isqrt(4*p),isqrt(4*p//m)
            for a,g in product(range(-A,A+1),range(-G,G+1)):
                if (a-p//2)%2 or (g-p//(2*m))%2:
                    continue
                theta,D = F(2*(p*a+m*z*g),n),F(2*(a*z+p*g),n)
                y = 1-theta
                if y>1 or t+y<F(5,4) or 2*t+y<2 or y<2*t-1:
                    continue
                if 3*d*m*(e+abs(D))**2>4:
                    continue
                if y*y/t+a*theta+g*m*D>8:
                    continue
                if d*((t+y-M)**2+3*m*(e+D)**2)>4:
                    continue
                yield r,k,a,g


def run():
    records = []
    for d,b,m in ((8,7,831),(8,9,733),(12,7,780),
                  (12,9,834),(28,7,946),(56,7,831)):
        L = list(entries(d,b,m))
        print("Signed sextic pair",d,b,m,L)
        records.extend((d,b)+q for q in L)
    assert len(records)==7 and all(q[0]==8 for q in records)


if __name__=='__main__':
    run()
