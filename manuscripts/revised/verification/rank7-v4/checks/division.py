"""Exact Frobenius-divisor search in a rational quadratic dimension plane.

Uses the coordinates d_i = H_i + alpha v_i in the paper. All operations
are on integers or fractions. The routine deliberately accepts arbitrary
positive rational s, including nonreciprocal-integer cases. A None result
means that the height remains to be treated, not that it was excluded.
"""
from fractions import Fraction as Q
from functools import lru_cache
from math import prod, gcd, isqrt

@lru_cache(maxsize=10000)
def factors(a):
    assert int(a) == a > 0
    a = int(a)
    p, out = 2, []
    while p*p <= a:
        if a % p == 0:
            e = 0
            while a % p == 0:
                e += 1
                a //= p
            out.append((p,e))
        p = 3 if p == 2 else p + 2
    if a > 1:
        out.append((a,1))
    return tuple(out)

@lru_cache(maxsize=10000)
def squared_divisors(a):
    div = [1]
    for p,e in factors(a):
        div = [x*p**j for j in range(2*e+1) for x in div]
    return tuple(sorted(div))

def content(H,v,s):
    """Enumerate positive integral j for the one-moving-pair searches in §16.
    This integrality is an additional hypothesis, not a consequence of
    the general plane bound. For instance row 30 has j=4/3. The functions
    in two.py and planes.py allow rational j where needed.
    """
    H,s = tuple(map(Q,H)),Q(s)
    B = sum(u*u for u in v)
    assert len(H) == len(v) and H[0] == 1 and not v[0] and B>0
    assert gcd(*v)==1 and all(u>=0 for u in v)
    assert sum(a*u for a,u in zip(H,v))==0
    assert s*sum(a*a for a in H)==1
    if (B/s)%1: return ()
    # q such that b = H + q v is integral exists. Check it directly.
    g,offset=0,Q(0)
    for a,u in zip(H,v):
        if not u:
            if not a or a%1: return ()
            continue
        h=gcd(g,u)
        r=pow(g//h,-1,u//h)
        offset=r*offset-((h-r*g)//u)*a
        g=h
    b=[a+offset*u for a,u in zip(H,v)]
    if any(x%1 for x in b): return ()
    choices=[]
    for i,(a,u) in enumerate(zip(H,v)):
        if not a*u:continue
        wedges=[u*z-b[i]*w for z,w in zip(b,v)]
        assert all(t.denominator==1 for t in wedges)
        C=sum(int(t)**2 for t in wedges)
        assert C == B*a*a+u*u/s and 0<C<=B/s
        choices.append((C,i))
    if not choices:return None
    C,i=min(choices)
    a,u=H[i],v[i]
    js=set()
    for n in squared_divisors(C):
        for w in (n,-n):
            j=s*(w-a*a+u*u/(s*B))/(a*u)
            if j>0 and not j%1:
                js.add(int(j))
    return tuple(sorted(js))

def tests(H,v,s,j,static=()):
    s=Q(s)
    B=sum(x*x for x in v)
    T=2+B*j*j/s
    if T%1 or isqrt(int(T*T-4))**2==T*T-4: return False
    ND=(T+2)/s**2
    if ND%1 or (ND*s)%1:return False
    for f in static:
        if (T-2)%f or ND%(f*f) or (s*ND)%f:return False
    for a,u in zip(H,v):
        tr=2*a+u*j/s
        n=a*a+a*u*j/s-u*u/(s*B)
        if not n or tr%1 or n%1 or (ND/n)%1 or (s*a*ND/n)%1:return False
        if not u and a<1:return False
        if u and tr<2 and n>tr-1:return False
    return True

def exponent(c,T,unit):
    a=unit(c)
    x,y,n=2,a,1
    while y<T:
        x,y,n=y,y*a-x,n+1
    return n if T==y else None
