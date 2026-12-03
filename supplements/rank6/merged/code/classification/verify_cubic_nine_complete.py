"""Exact arithmetic and orbit bounds for the fully self-dual cubic field of conductor nine."""
from fractions import Fraction as Q
from functools import cache
from itertools import combinations, product
from math import isqrt, prod
from pathlib import Path
import sys

try:
    from verify_cubic_thirteen_complete import real_quadratic_options, valuation_two
except ImportError:
    from r9_verify_cubic_thirteen_complete import real_quadratic_options, valuation_two
from sympy import factorint

T = Q(1,10**6)
SLOPES = tuple(map(Q, ("1/4","1/2","3/4","1","5/4","3/2","2","3","4","8")))
ROUNDING = 10**9


@cache
def sqrt_up(x):
    n = isqrt((x.numerator*ROUNDING**2)//x.denominator)
    return Q(n+1,ROUNDING)


@cache
def factors(n):
    return factorint(n)


def signs_at_prime(x,p):
    e=0
    while x % p == 0:
        e += 1
        x //= p
    unit = 1 if pow(x%p,(p-1)//2,p)==1 else -1
    return e%2,unit


def local(triple,disc):
    s=1-sum(Q(1,x) for x in triple)
    a=-valuation_two(s)
    C=prod(triple)*disc
    e=valuation_two(C)
    if a<max(valuation_two(x) for x in triple) or (a-e)%2:
        return False
    unit=2**a*s
    if (unit.numerator*pow(unit.denominator,-1,4)-2-(C>>e))%4:
        return False
    rational=list(triple)
    if disc!=1:
        f=next(x for x in triple if triple.count(x)>=2)
        rational.remove(f)
        rational.remove(f)
        h=rational[0]
        for p,k in factors(f).items():
            if (p>2 and k==1 and h%p and disc%p==0
                    and p%9 not in (0,3,6,1,8)):
                return False
        complementary=rational+[2*f,2*disc*f]
    else:
        complementary=list(triple)
    for x in rational:
        other=list(triple)
        other.remove(x)
        for p,k in factors(x).items():
            if (k==1 and all(y%p for y in other)
                    and (p>3 or p==2)):
                return False
    for p in factors(C):
        if p==2 or p%9 in (1,8):
            continue
        data=[signs_at_prime(z,p) for z in [C,C,C]+complementary]
        odd=[u for v,u in data if v==1]
        # The determinant is square. Even-valuation entries occur an
        # even number of times in mixed factors of the Hasse invariant.
        assert len(odd)%2==0
        sign=(-1 if p%4==3 and (len(odd)*(len(odd)-1)//2)%2 else 1)
        if odd and sign*prod(odd)<0:
            return False
    return True


@cache
def harmonic_q_max(s):
    # s is a lower bound on the trace. The right side decreases with x.
    x=(s-3*T)/2
    if x>Q(1,3):
        return -100
    w=9*x*x
    ceilings=[]
    for u in SLOPES:
        peak=sqrt_up(1+u+u*u)/3
        at_one=sqrt_up(1-u+u*u)/3
        ceilings.append(2*((1-w)*peak+w*at_one-x)/u+3*T+3*Q(9,4000))
    return min(ceilings)


@cache
def choices(f,half=False):
    if f%2:
        return (Q(1),)
    if half:
        return tuple(Q(j,2) for j in range(-2*f,2*f+1)
                     if 3*j*j<=4*f*f and (j-2)**2<=20*(f-1))
    return tuple(Q(j) for j in range(-f,f+1,2)
                 if 3*j*j<=f*f and (j-1)**2<=5*(f-1))


def finite_indicators(triple,disc):
    qmax=harmonic_q_max(1-sum(Q(1,x) for x in triple))
    if qmax < 0:
        return []
    if disc==1:
        weights=[(f,1,choices(f)) for f in triple]
    else:
        f=next(x for x in triple if triple.count(x)>=2)
        rest=list(triple)
        rest.remove(f)
        rest.remove(f)
        weights=[(f,2,choices(f,True)),(rest[0],1,choices(rest[0]))]
    retained=[]
    for js in product(*(options for _,_,options in weights)):
        values=[j/f for j,(f,_,_) in zip(js,weights)]
        q=1-sum(m*l for l,(_,m,_) in zip(values,weights))
        if (q<=qmax and q*q+3*sum(m*l*l for l,(_,m,_) in zip(values,weights))<=1):
            retained.append(js)
    return retained


def verify_tail():
    # At h>1000, the last row is rational and unique at its codegree.
    # Range bounds for the first two rows follow by monotonicity.
    for a,b in [(7,7),(4,13),(5,8),(6,7)]:
        assert 1-Q(1,a)-Q(1,b)-Q(1,1000)-3*T > Q(2,3)
    assert (Q(9,125)*1000-1)**2>5*999
    for a,b in [(4,b) for b in range(6,13)]+[(5,b) for b in range(5,8)]:
        s=1-Q(1,a)-Q(1,b)-Q(1,1000)
        qmax=harmonic_q_max(s)
        for ja,jb in product(choices(a),choices(b)):
            la,lb=ja/a,jb/b
            qlo=1-la-lb-Q(9,125)
            assert qlo>qmax or max(0,qlo)**2+3*(la*la+lb*lb)>1,(a,b,ja,jb)


def main():
    verify_tail()
    assert 5*T < Q(9,4000)**2
    assert 1-Q(3,10)-3*T>Q(2,3)
    assert 1-Q(1,4)-Q(2,25)-3*T>Q(2,3)
    all_profiles={}
    for a in range(4,10):
        for b in range(a,25):
            if (a,b) in ((4,4),(6,6)):
                continue
            for h in range(b,1001):
                triple=(a,b,h)
                if a*b*h%2:
                    continue
                s=1-sum(Q(1,x) for x in triple)
                if s-3*T>Q(2,3):
                    break
                dis=[1]
                for f in set(triple):
                    if triple.count(f)>=2:
                        dis.extend(real_quadratic_options(f))
                for d in dis:
                    if local(triple,d):
                        valid=finite_indicators(triple,d)
                        if valid:
                            all_profiles[(triple,d)]=valid
    # Cases already covered by the unramified-five argument.
    for key in list(all_profiles):
        (a,b,h),d=key
        if ((a,b)==(4,5) or (a,b,h)==(4,10,10)
                or ((a,b)==(5,5) and (h%5 or h==20))):
            del all_profiles[key]
    assert set(all_profiles)=={((4,9,9),1),((4,9,16),1)},all_profiles
    assert all_profiles[((4,9,16),1)]==[(2,1,4)]
    fs=(4,9,16)
    s=1-sum(Q(1,x) for x in fs)
    l=[Q(2,4),Q(1,9),Q(4,16)]
    q=1-sum(l)
    E=1-q*q-3*sum(v*v for v in l)
    assert E==Q(1,162)
    for k in (-1,0,1):
        S=((Q(1-k,4),0,Q(k,4)),(0,Q(6,9),0),(Q(k,4),0,Q(13,16)-Q(k,4)))
        res=((1-q)*s-3*sum(li/fi for li,fi in zip(l,fs)))**2
        res+=3*sum(((1-q)/f-sum(v*row[j] for v,row in zip(l,S)))**2
                   for j,f in enumerate(fs))
        assert res>E
    print("All tail prefixes and the residual (4,9,16) projection are excluded.")


if __name__=="__main__":
    main()
