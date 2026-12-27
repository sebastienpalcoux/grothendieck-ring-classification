"""Discriminant five, small t and one supplementary signed pair."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations_with_replacement as reps
from math import isqrt, prod

from highpu import fundamental as disc
from signedone import root
from goldsignone import dis
from integral import factors
tt = 3000000


def short_bounds():
    # At t<=1/tt, b is half the trace at a static label. When it is odd
    # we retain even the cases of a repeated multiple of five.
    t = Q(1,tt)
    H = 4*(3*t+root(7*t))
    assert H < Q(62,10000)
    rows=[]
    for a in range(4,53,2):
        for b in range(isqrt(8*a)+1):
            if b%2 and (a%5):
                continue
            err=2*(Q(b+2,a)-Q(1,2))**2
            if err<=H:
                rows.append((a,b,err))
    for data in reps(rows,4):
        room=H-sum(r[2] for r in data)
        if room<0:
            continue
        fs=tuple(a for a,b,d in data)
        if any(b%2 and fs.count(a)<2 for a,b,d in data):
            continue
        x=1-sum(Q(1,a) for a in fs)
        r=1-sum(Q(b,a) for a,b,d in data)
        P=8-sum(Q(b*b,a) for a,b,d in data)
        if x<=0 or P*x<r*r or 2*sum(Q(b*b,a*a) for a,b,d in data)+r*r/2>1:
            continue
        if abs(r+2*x-1)>root(room)+H/4:
            continue
        p=2*(x.denominator*t)**2/(x-t)
        err=2*root((t+p)*P)
        h=2*x+r-2*t-4*p-err
        if (x-t-2*p)**2>Q(1,5) or r-err>root(Q(1,5)):
            continue
        if not any(dis((0,0,j,1,1,1,1),fs) for j in (2,3)):
            continue
        yield x,(Q(9,5)-max(0,h)**2)/8,fs


def ordinary():
    for a in range(3):
        for gs in reps([g for g in range(24,97,6) if g%9],a):
            for h in range((6-3*a)//2+1):
                for rest in reps([8,12],6-3*a-2*h):
                    ar=tuple(sorted([6,6]*a+list(gs)+[6,12]*h+list(rest)))
                    s=1-sum(Q(1,i) for i in ar)
                    if s<Q(32,100):
                        yield s,ar


def possible_primes(masses, lower):
    """Primes at which u could have order 2n, with 3 | n and n >= lower."""
    out=set()
    for s in masses:
        for p,_ in factors(s.numerator):
            if p<2*lower-1:
                continue
            cap=(p-1)//2 if p%5 in (1,4) else p+1
            if cap%6==0 and cap>=2*lower:
                out.add(p)
    return out


def run():
    pairs=list(short_bounds())
    print("Five, one signed pair, tiny t. Static lists",len(pairs))
    assert all(x>=Q(3,10) and x.denominator<=80 and x.numerator<=31
               and o<Q(101,1000) and F[0]==4 and
               all((2*3*5)**5%g==0 for g in F) for x,o,F in pairs)
    S=set(s for s,a in ordinary())
    print("  ordinary masses, largest numerator",len(S),max(s.numerator for s in S))
    assert min(S)==Q(1,4) and max(s.numerator for s in S)==337
    assert possible_primes(S,15)=={47}
    # u^4 + u^(-4) = 47, so the order there divides sixteen.


if __name__=="__main__":
    run()
