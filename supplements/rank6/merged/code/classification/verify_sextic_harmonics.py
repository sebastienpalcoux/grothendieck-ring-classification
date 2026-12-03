"""Rational upper certificates for the sextic first and second cyclotomic moments."""
from fractions import Fraction as Q
from math import gcd, isqrt, lcm
from sympy import factorint, kronecker_symbol, mobius, totient

# Common slope times 30, then (first-moment slope times 20,
# rational trace multiplier times 20, prime of the unipotent projection).
CERTIFICATES = {
 (5,13):(86,[(20,30,5),(30,31,13),(13,5,13)]),
 (5,19):(156,[(40,45,5),(66,43,19),(13,4,19)]),
 (8,13):(87,[(20,14,2),(30,31,13),(20,4,2)]),
 (13,7):(80,[(19,47,13),(27,22,7),(15,4,13)]),
 (17,7):(72,[(-3,49,17),(24,21,7),(14,-3,7)]),
 (29,7):(106,[(17,65,29),(38,24,7),(19,3,29)]),
 (37,7):(130,[(14,65,37),(51,25,7),(17,2,7)]),
 (40,7):(146,[(20,8,5),(59,26,7),(20,3,2)]),
 (41,7):(152,[(-5,39,41),(62,26,7),(17,-2,7)]),
}

def sqrt_upper(number):
    number=Q(number)
    precision=10**8
    return Q(isqrt((precision**2*number.numerator)//number.denominator)+1, precision)


def harmonic_bound(f, ch, r, y, p):
    phi=int(totient(f))
    mu=int(mobius(f))
    if f % 2:
        a=sqrt_upper(f*(1+r*r+2*r*ch))/phi
        b=sqrt_upper(f*(1+r*r-2*r*ch))/phi
    else:
        a=b=max(abs(r),1)*sqrt_upper(f)/phi
    w=max(abs(y)/(p-1),a-y*mu/phi, (a+y*mu/phi)/2,
          b+y*mu/phi, (b-y*mu/phi)/2, sqrt_upper(f)/phi)
    extra=max(0,abs(y)-w)
    return w+extra/Q(p**factorint(f)[p]), w+y+extra


def verify():
    for (a,b),(slope,cert) in CERTIFICATES.items():
        common=Q(slope,30)
        ch=int(kronecker_symbol(a,2))
        total=Q(0)
        for f,re,multiplicity,(r,y,p) in zip((a,b,lcm(a,b)),(ch,Q(-1,2),Q(-ch,2)),(1,2,2),cert):
            r,y=Q(r,20),Q(y,20)
            base,d=harmonic_bound(f,re,r,y,p)
            assert d>=0
            slope=abs(common-r)
            xlim=sqrt_upper(Q(1,f))
            arg=min(xlim,slope/(2*d)) if d else xlim
            total+=multiplicity*(base+slope*arg-d*arg**2)
        # sum x = 1-6/D; sum y >= 1-6 sqrt(6/D). D>10^8.
        upper=total-common*(1-Q(6,10**8))
        lower=1-6*sqrt_upper(Q(6,10**8))
        assert upper<lower
        print((a,b),"upper <=",float(upper),"lower >=",float(lower))

if __name__=="__main__":
    verify()
