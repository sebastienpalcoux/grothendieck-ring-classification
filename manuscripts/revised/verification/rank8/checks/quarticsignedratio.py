"""Exclusion of a small signed pair with quadratic ratio.

Python standard library. All divisions are rational. Only square roots
are rounded, downwards to multiples of 10^(-14). The proof gives the
slack 10^(-6) used below.
"""
from fractions import Fraction as F
from functools import cache
from math import gcd, isqrt

SLACK = F(1,10**6)


def root(q):
    return F(isqrt(int(q*10**28)),10**14)


def fields():
    # Conductors of the quadratic fields fixed by j,i,k, respectively.
    for d0,d in [(5,5),(2,8),(3,12)]:
        for b0 in range(2,141):
            if d0 == b0 or any(b0 % (i*i)==0 for i in range(2,isqrt(b0)+1)):
                continue
            c0=d0*b0//gcd(d0,b0)**2
            b=b0 if b0%4==1 else 4*b0
            c=c0 if c0%4==1 else 4*c0
            if max(b,c)<=140:
                yield d,b,c


def candidates():
    for d,b,c in fields():
        for V in range(1,570):
            if isqrt(V*(V+4)//b)**2*b != V*(V+4):
                continue
            sigma=root(F(V,V+4))
            for L in range(1+3*V//10,1+57*V//100):
                t=F(L,V)
                q={d:t,b:t*sigma,c:t*sigma}
                if any(g*q[g]**2>gcd(g,4)+SLACK for g in (d,b,c)):
                    break
                for S in range(1+24*V//100,L+1):
                    s=F(S,V)
                    Q=max(abs(2*t-1),6*s*s-6*s+2-t,
                          1-4*(1-t)+(1-t)**2/(s*(1-s)))
                    if d*Q**2>gcd(d,4)+SLACK or root(d)*(Q+t)>2+SLACK:
                        continue
                    for n in range(1,S+1):
                        pb=(F(2*n,V)-s)*sigma
                        if not mode(b,q[b],pb):
                            continue
                        H=F(S*S+n*(S-n)*V,L*L)
                        for P in range(1,int(H)+1):
                            if P>=H or (s==t and (P-1)*L%V):
                                continue
                            pc=P/H*(s-pb)-s
                            if not mode(c,q[c],pc):
                                continue
                            pd=-s-pb-pc
                            if root(d)*(Q+t)>2-(2 if d==5 else 1)*d*pd**2+SLACK:
                                continue
                            if mode(d,q[d],pd):
                                yield d,c,H/P-1


def mode(g,q,p):
    return (g*p**2<=gcd(g,2)+SLACK and
            g*(2*p**2+q**2)<=4+SLACK and
            (g%2 or root(g)*q+g*p**2<=2+SLACK))


@cache
def traces(d,m):
    # All positive norm-one units are powers of the one with least trace > 2.
    T={5:3,8:6,12:4,24:10,40:38}[d]
    assert all((isqrt((j*j-4)//d)**2*d==j*j-4)==(j==T) for j in range(3,T+1))
    x,y=2%m,T%m
    terms=set()
    while True:
        terms.add(x)
        x,y=y,(T*y-x)%m
        if (x,y)==(2%m,T%m):
            return terms


def compatible(d,c,r,m):
    other={(x-2)*r.denominator%m for x in traces(c,m)}
    return any((x+2)*r.numerator%m in other
               for x in traces(d,m))


def run():
    rows=list(candidates())
    remain=[row for row in rows if all(compatible(*row,m) for m in range(2,125))]
    print('Small signed pair with quadratic ratio',len(rows),len(remain))
    assert len(rows)==5554 and not remain


if __name__=='__main__':
    run()
