"""Exact conductor-19 and short-denominator certificates in cubic Perron degree."""
from fractions import Fraction as Q
from itertools import combinations_with_replacement
from sympy import factorint
from verify_sextic_harmonics import harmonic_bound, sqrt_upper


def candidates(c):
    t = Q(1, 10**6)
    # All denominators below 25 for every c >= 19, even if a=b=4.
    assert (Q(1,2)-Q(1,25)-3*t)**2 > Q(4,c)
    return {
        f for f in combinations_with_replacement(range(4,25),3)
        if (1-sum(Q(1,a) for a in f)-3*t)**2 <= Q(4,c)
    }


def survives_singleton(f,c):
    for j,a in enumerate(f):
        for p,v in factorint(a).items():
            if v != 1 or p==c or any(x%p==0 for i,x in enumerate(f) if i!=j):
                continue
            if p>3 or pow(p,(c-1)//3,c)!=1:
                return False
    return True


def verify():
    known = {(4,4,4),(4,4,5)}
    for c in (37,43,61,63):
        assert candidates(c) <= known
    assert candidates(31)-known == {(4,4,6),(4,4,7),(4,5,5)}
    c=19
    surviving={f for f in candidates(c)-known if survives_singleton(f,c)}
    assert surviving == (
        {(4,4,h) for h in (8,9,16,18,19)}
        | {(4,5,5),(4,5,10),(4,6,6),(5,5,5)}
    )
    for h in (8,16,18):
        assert (Q(1,4)+Q(1,h)).denominator%2==0
    for c,p in ((31,3),(31,5),(31,7),(19,2),(19,3),(19,5)):
        assert pow(p,(c-1)//3,c)!=1
    u,y=Q(3),Q(21,10)
    b,F=harmonic_bound(19,Q(-1,2),1/u,y/u,19)
    t=Q(1,10**6)
    s,q=Q(3,8),Q(4,9)
    lhs=(s-3*t+u*(q-3*t))/2-3*u*sqrt_upper(5*t)/2
    rhs=u*(b-F*((s-3*t)/2)**2)
    assert F>=0 and lhs-rhs>Q(16,100)
    for c,s,u,y in [(7,Q(4,7),Q(7,8),Q(9,10)), (9,Q(2,3),Q(29,40),Q(3,2)),
                    (13,Q(2,5),Q(21,20),Q(27,20))]:
        p=3 if c==9 else c
        b,F=harmonic_bound(c,Q(-1,2),1/u,y/u,p)
        lhs=(1+u)*(s-3*t)/2-3*u*sqrt_upper(5*t)/2
        rhs=u*(b-F*((s-3*t)/2)**2)
        assert F>=0 and lhs-rhs>Q(2,100)
    print("Cubic conductors above 13 excluded; conductor-19 moment margin exceeds 0.16.")


if __name__=='__main__':
    verify()
