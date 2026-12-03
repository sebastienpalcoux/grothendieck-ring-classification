"""Certify the four full-degree exclusions by rational interval arithmetic."""
from fractions import Fraction as Q
from math import isqrt, lcm
from functools import cache


@cache
def upper_sqrt(x):
    scale = 10**12
    return Q(1 + isqrt(x.numerator * scale**2 // x.denominator), scale)


def envelope(f, chi_two, slope, r):
    if f % 2:
        peak = upper_sqrt(Q(1+r*r+2*abs(r*chi_two), f))
        at_one = upper_sqrt(Q(1+r*r+2*r*chi_two, f))
    else:
        peak = upper_sqrt(Q(max(r*r, 4), f))
        at_one = upper_sqrt(Q(r*r, f))
    curvature = f * (peak-at_one)
    delta = abs(slope-r)
    xmax = upper_sqrt(Q(1, f))
    x = min(xmax, delta/(2*curvature)) if curvature else xmax
    return peak+delta*x-curvature*x*x


def verify():
    for d,b,sign,w,rr,target in [
        (8,7,0,2,(2,1,2),Q(81,100)),
        (8,9,0,2,(2,1,2),Q(57,100)),
        (13,9,-1,4,(1,Q(7,3),4),Q(19,100)),
        (17,9,1,4,(-Q(1,2),Q(7,3),Q(7,3)),Q(30,100)),
    ]:
        fields = ((d,sign,1),(b,-Q(1,2),2),(lcm(d,b),-Q(sign,2),2))
        bound = sum(mult * envelope(f,chi,Q(w),Q(r))
                    for (f,chi,mult),r in zip(fields,rr))
        bound -= w*(1-Q(6,10**8))
        assert bound < target < 1-6*upper_sqrt(Q(6,10**8)), (d,b,bound)
        print((d,b), 'upper bound', target)


if __name__ == '__main__':
    verify()
