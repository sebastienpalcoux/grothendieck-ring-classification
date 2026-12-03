"""Quartic screen for a real quadratic complementary algebra of rational codegree."""
from fractions import Fraction as Q
from functools import cache
from itertools import combinations_with_replacement, product
from math import isqrt
try:
    from verify_quartic_unequal import T, field_data, sqrt_upper, upper
    from verify_quartic_harmonics import factors, discriminant, bound
except ImportError:
    from r9_verify_quartic_unequal import T, field_data, sqrt_upper, upper
    from r9_verify_quartic_harmonics import factors, discriminant, bound


@cache
def rows(f,d):
    J = 2*f
    A,B = isqrt(J-4),isqrt(J//d)
    bvec = [v for v in product(range(-B,B+1),repeat=5) if sum(x*x for x in v) == J//d]
    out = set()
    for a in combinations_with_replacement(range(-A,A+1),5):
        if sum(x*x for x in a) != J-4:
            continue
        for b in bvec:
            if sum(i*j for i,j in zip(a,b)) or any((i*i-d*j*j)%4 for i,j in zip(a,b)):
                continue
            out.add((2+sum(a),sum(b)))
    return out


def verify():
    kept = []
    for (ty,spec),chars in {(ty,spec):chars for ty,spec,chars in field_data()}.items():
        for f in range(4,100):
            s=1-Q(2,f)
            if s > 4*T+sum(bound(h) for h,_ in chars):
                break
            ub = upper(chars[1:],chars[0],s,Q(0))
            if ub < Q(1,3):
                continue
            for d in range(5,f+1):
                if 2*f%d:
                    continue
                k=d if d%4==1 else d//4
                if discriminant(k) != d or max(factors(k).values()) > 1:
                    continue
                if any(ty=='V' or spec[0]%p for p in factors(k) if p!=2):
                    continue
                if k%2==0 and any(h%2 for h,_ in chars):
                    continue
                inside = d in [h for h,_ in (chars[:1] if ty=='C' else chars)]
                for a,b in rows(f,d):
                    if (f%2 and (a!=2 or b)) or (b and not inside):
                        continue
                    q=1-Q(a,f)
                    if 2*d*b*b<=f*f and Q(1,3)<=q<=ub:
                        kept.append((ty,spec,d,f,a,b))
    assert kept == [('C',(5,15,0),5,5,2,0),('C',(5,20,0),5,5,2,0)], kept
    assert 2*sqrt_upper(Q(1,5))+4*sqrt_upper(Q(1,20)) < 2*(Q(3,5)-4*T)+Q(3,5)-4*(T+sqrt_upper(5*T))
    print('The only large equal-codegree nonsplit profile has both codegrees five and cyclic conductor 15.')


if __name__=='__main__':
    verify()
