"""Exact enumeration of the complementary cubic codegrees at arbitrary D>3500."""
from fractions import Fraction as Q
from math import isqrt
from verify_cubic_600 import packet,setup


def ge_sqrt_sum(r, x, y):
    return r>0 and r*r-x-y>0 and (r*r-x-y)**2>4*x*y


def verify():
    u=Q(7,19)
    c2=max(7*(1-u+u*u)/25, (1+u+u*u)/7, 7*u*u/36)
    t=Q(1,70)+Q(1,3500)
    lhs=(1+u)*(1-3*t)/2
    x=45*u*u*t*(1-t)/4
    y=2*c2*(1-(1-3*t)**2/4)**2
    assert ge_sqrt_sum(lhs,x,y)
    assert (1-Q(3,3500)-Q(3,54))**2>Q(8,9)
    result=set()
    for a in range(4,73):
        for b in range(a+1,73):
            for pol,_ in packet((a,b),70):
                m,e,n=pol
                c,*_=setup((a,b))
                if c*c>n or n%(c*c):continue
                if c>=9 and min(162-m,3*54**2-108*m+e,54**3-54**2*m+54*e-n)<0:continue
                s=Q(e,n)
                if s*s-Q(3*m,n)+max(0,1-s-Q(3,3500))**2/4<=Q(1,c):
                    result.add((c,pol))
    assert result=={(7,(28,196,392)),(7,(42,441,1323))}
    print("All-height complementary cubic packets:",sorted(result))


if __name__=="__main__":verify()
