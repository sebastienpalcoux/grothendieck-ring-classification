"""Cyclic cubic fields with five rational supplementary codegrees.

The split calculation uses a norm congruence, the inert calculation
uses the first two moments. Both start with reciprocal identities.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import gcd, isqrt, lcm

from integral import factors, divisors


@lru_cache(None)
def conductors(lo,hi):
    return [d for d in range(lo,hi+1)
            if all(p==3 and j==2 or p%3==1 and j==1
                   for p,j in factors(d))]


def fives():
    # 2/g+2/h+1/i+1/j=4/5, g,h=5 mod 25.
    result = []
    for h in range(30,281,25):
        for i in range(4,7):
            t = Q(2,5)-Q(2,h)-Q(1,i)
            if t<=0 or t.numerator!=1:
                continue
            j = t.denominator
            if j>=i and i%5 and j%5:
                result.append(tuple(sorted((5,5,h,i,j))))
    return result


def rec(F):
    return 1-sum(Q(1,i) for i in F)


def first(c,k):
    """First k positions before the remaining ones are determined."""
    def loop(F,s):
        if len(F)==k:
            yield F
            return
        i = max(F or (4,))
        while k<5 or i<=256:
            low = s-Q(5-len(F),i)
            if low>0 and c*low**2>4:
                break
            if i!=5 and (i!=4 or F.count(4)<(2 if k==4 else 1)):
                if k==4 and c==31 and len(F)==3 and F[1]==4 and F[2]<8:
                    if i>7:
                        break
                yield from loop(F+(i,),s-Q(1,i))
            i += 1
    yield from loop((),Q(1))


def indicator_lists(F):
    # Mean on the full packet of a common codegree
    choices = []
    for f,r in Counter(F).items():
        if f%2:
            choices.append([(Q(1),)*r])
        elif f==4:
            choices.append([(Q(0),)*r])
        else:
            h = min(isqrt(8*r*f),isqrt(r*f*f//3))
            choices.append([(Q(2*i,r),)*r for i in range(-(h//2),h//2+1)])
    for L in product(*choices):
        yield sum(L,())


def moment(F,b,s,t,L):
    if t*t+3*sum((x/f)**2 for x,f in zip(b,F))>1:
        return False
    if t+1+s<3*L or (t+3-4*s)*(1-L)<2*(1-s)**2:
        return False
    for a,k in ((2,4),(-2,3)):
        g = 1+t+a*s
        if g*g+3*sum(((x+a)/f)**2 for x,f in zip(b,F))>k*g:
            return False
    return True


@lru_cache(None)
def packets(F):
    s = rec(F)
    L = s*s+3*sum(Q(1,f*f) for f in F)
    if 2*L>1+s:
        return ()
    out = []
    for b in indicator_lists(F):
        t = 1-sum(x/f for x,f in zip(b,F))
        if moment(F,b,s,t,L):
            out.append((b,t))
    return tuple(out)


def root(t):
    return isqrt(t.numerator//t.denominator)


def above(t):
    return Q(1+root(t*10**20),10**10)


def local(c,F,split):
    a = lcm(*F)
    h = max(f&-f for f in F)
    if h==1 or sum(f%h==0 for f in F)%2==0:
        return False
    if split and any(a%p for p,r in factors(c)):
        return False
    if not split and h==2:
        return False
    for p,r in factors(a):
        if c%p and r==1:
            G = [f for f in F if f%p==0]
            if len(G)<3 or len(G)==3 and len({f%(p*p) for f in G})>1:
                return False
            if c==37 and p==3:
                return False
    return True


def big(c,F):
    s = rec(F)
    a = lcm(*F)
    n = lcm(c*c,a**3)
    if c%9==0 and a%3==0 and a%9:
        n = lcm(n,243)
    n = max(n,6*c*c)
    D = max(root(n*s/3),n*(s*s-Q(1,c))/9)
    assert D>0
    z = 3*above(Q(7,D))
    for b,t in packets(F):
        for k in (-4,-2,0,2,3,4,5,6,8,12):
            r = Q(k,2)
            H = max(r*r-r+1,r*r/4+r/2+1,Q(1))
            if abs(t+r*s)>2*above(H/c)+3*(abs(r)+1)/D+z:
                break
        else:
            yield b


def inert():
    result = []
    for c in conductors(37,576):
        if c==43:
            continue
        for F in first(c,5):
            if not local(c,F,False):
                continue
            for b in big(c,F):
                result.append((c,F,b))
    return result


def polynomials(c,L,A,C):
    # Work in a progression using L*C | A^2*B-9*A*C.
    mod = L*C
    d = gcd(A*A,mod)
    if 9*A*C%d:
        return
    m = mod//d
    b = ((9*A*C//d)*pow(A*A//d,-1,m))%m
    for B in range(b or m,A*A//4+1,m):
        if B%C or (B*B-3*A*C)%mod:
            continue
        z = A*A*B*B-4*B**3-4*A**3*C-27*C*C+18*A*B*C
        if z>0 and isqrt(z)**2==z and isqrt(z)%c==0:
            yield B


@lru_cache(None)
def last(T):
    return divisors(T+27)


def split():
    result = set()
    profiles = set(first(31,4)) | set(first(43,4))
    for H in sorted(profiles):
        a = lcm(*H)
        for e,C in ((1,1),(3,1),(3,3),(3,9)):
            for g in divisors(a):
                for w in last((a*e//g)**3//C):
                    f = g*w
                    if f<max(H) or gcd(a//g,w)!=1:
                        continue
                    F = H+(f,)
                    ell = a*w
                    L = e*ell
                    A = L-sum(L//x for x in F)
                    if A<=0 or 31*A*A>4*L*L or ell%2 or (e==3 and ell%3):
                        continue
                    if 3*A*(27*C-A**3)%L:
                        continue
                    for c in conductors(31,min(1024,4*L*L//(A*A))):
                        if c==31 and F[1]==4 and F[2]<8 and F[3]>7:
                            continue
                        if not local(c,F,True) or (C!=1 and c%3):
                            continue
                        if c%9==0 and ell%3==0 and ell%9:
                            if L**3%(C*243) or L**3%(C*729)==0:
                                continue
                        if L**3%(C*c*c) or L**3<6*c*c*C:
                            continue
                        result.add((c,L,A,C))
    return sorted(result)


def run():
    W = fives()
    print("Cubic five-column",W)
    for F in W:
        for c in conductors(31,4//rec(F)**2):
            assert not local(c,F,True)
            assert c in (31,43) or not list(big(c,F))
    X = split()
    print("Cubic split",len(X),"polynomial tests")
    assert not [B for args in X for B in polynomials(*args)]
    Y = inert()
    print("Cubic inert",Y)
    assert Y==[(63,(6,6,6,6,12),(1,1,1,1,4))]
    assert not list(polynomials(63,252,63,21))


if __name__=='__main__':
    run()
