"""Rational character rows in the quartic case, lengths at least eight."""
from functools import cache
from itertools import product
from math import prod, isqrt
from fractions import Fraction as F
from collections import Counter
from quarticfour import (ds, cyclic, windows, prices, high, indicators,
                         factors, ordp, oddpart, CUT, THREE, EPS, joint, R, root)

FIFTEEN=(5,15,15)


@cache
def upper(p,cap):
    return min((v+cap+F(1,2)+(m+F(1,2))*F(3,5))/
               (l+1+F(8,5)*(m+F(1,2))) for l,m,v in windows(p)[1])


@cache
def lower(n):
    return 1-sum(F(1,r) for r in n)


def prefixes():
    for f in range(8,14):
        cap=F(16,33) if f==8 else F(4,7)
        for g in range(f,18):
            for k in range(g,40):
                if g==8 and k<=9:continue
                n=f,g,k
                lo=lower(n)-F(1,k)
                if lo>=F(69975,100000):break
                for p in high():
                    if lo<=upper(p,cap):
                        yield p,n,cap


def unbounded():
    out=[]
    for p,n,cap in prefixes():
        s=lower(n)-F(1,CUT)
        if s>upper(p,cap):continue
        for w in product(*(indicators(t,1) for t in n)):
            Q=1-sum(F(i,t) for i,t in zip(w,n))
            a=max(2*s-1,Q-F(29,1000))
            b=Q+F(29,1000)
            if a<=b and prices(p,s,a,max(5*s-2*b-2,s+(a-1)/2),cap):
                out.append((ds(p),n,w))
    return out


def candidates(p,n,cap):
    M=lower(n)-upper(p,cap)
    H=min(CUT-1,int(1/M)) if M>0 else CUT-1
    a=cyclic(p)
    for j in range(1,a+1,2):
        if a%j:continue
        for t in (1,2):
            u=t*oddpart(j*prod(n))
            for i in range(1,isqrt(H//u)+1):
                v=u*i*i
                if v>=n[-1]:yield n+(v,)


def possible(p,n):
    s=lower(n)
    r=prod(n)
    a=cyclic(p)
    disc=prod(ds(p))
    if ordp(r*disc)%2 and any(d%2 for d in ds(p)):return False
    twice=sum(t%4==2 for t in n)
    if twice not in (0,2) or (twice and all(t%4 for t in n)):return False
    for l in factors(r):
        if l==2:continue
        U=a*r
        v=ordp(U,l)
        if v%2 or pow(U//l**v,(l-1)//2,l)!=1:return False
        b=[ordp(t,l) for t in n]
        m=max(b)
        if ordp(s.denominator,l)!=m:return False
        if m>1 and 1 in b:
            z=sum(t for t,j in zip(n,b) if j==1)
            if b.count(1)!=2 or z%(l*l) or z<2*l*l:return False
        if m==1 and (l==3 or (disc%l and b.count(1)<4)):return False
        if (l==3 and ds(p)==FIFTEEN and m%2==0
                and all(j==1 or j%2==0 for j in b)):return False
    return True


@cache
def tilted(p,s,q,r,cap):
    """One favorable sign for the third rotation, away from conductor three."""
    assert all(d%3 for d in ds(p))
    for l,m in THREE:
        loss=sum(max(F(joint(*c,l,m,20),R),40*root(F(1,c[0]))) for c in p)
        if l*s+m*q+20*r>loss+20*(cap+EPS):return False
    return True


def weights(p,n,cap):
    s=lower(n)
    j=[t for t in n if t%3==0]
    for w in product(*(indicators(t,1) for t in n)):
        if sum(F(1-i,t) for i,t in zip(w,n) if t%4==2):continue
        q=1-sum(F(i,t) for i,t in zip(w,n))
        lam=1+q-2*s
        if lam<0 or q>1:continue
        if lam*(3-lam)<4*sum(F(i-2,t)**2 for i,t in zip(w,n)):continue
        r=max(s+(q-1)/2,5*s-2*q-2)
        if not j:r=max(r,s)
        if not prices(p,s,q,r,cap):continue
        if all(d%3 for d in ds(p)) and j in ([9],[9,9],[9]*4):
            rt=s+F(len(j),9) if len(j)<4 else F(2,3)
            if not tilted(p,s,q,rt,cap):continue
        yield w


def finite():
    out=[]
    for p,n,cap in prefixes():
        for L in candidates(p,n,cap):
            if possible(p,L):
                out.extend((ds(p),L,w) for w in weights(p,L,cap))
    return out


def run():
    assert all(upper(p,F(4,7))<F(69975 if ds(p)==FIFTEEN else 66403,10**5)
               for p in high())
    a=unbounded()
    print("Rational quartic rows, h >= 10000, prefixes and counts",
          sorted(Counter(n for d,n,w in a).items()))
    assert len(a)==27 and all(d==FIFTEEN for d,n,w in a)
    assert all(n.count(10)!=2 or sum(y for i,y in zip(n,w) if i==10)!=2
               for d,n,w in a)
    b=finite()
    print("  h < 10000, counts by length",
          sorted(Counter(n for d,n,w in b).items()))
    detail={(d,n,tuple(sorted(zip(n,w)))) for d,n,w in b}
    print("  up to permutation of equal lengths")
    for d,n,v in sorted(detail):print("   ",d,n,tuple(w for t,w in v))
    assert len(b)==27 and len(detail)==18
    for p in high():
        if ds(p)==(8,16,16):
            assert not prices(p,F(5,8),F(1,4),F(5,8),F(2,5))


if __name__=="__main__":run()
