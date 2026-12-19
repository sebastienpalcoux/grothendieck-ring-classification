"""Matching the ordinary character order with an octic signed orbit."""

from functools import lru_cache
from itertools import product
from math import isqrt, prod

from octic import R, rootinv, up, power, ids, subsets
from octic_units import I, S, basis, lattice, expdiff
from octic_rays import (HEIGHT, B, ERR, logmatrix, logbound, points, dot, grid,
                        coarse, rows, actions, powers, weight, moments)


@lru_cache(None)
def data(n,ds):
    w,E,action = basis(n,ds)
    A = logmatrix(w,E)
    L = lattice(n,w,E,action)
    return w,action,A,L,powers(E[0])


def probabilities(n,ds,v):
    w,action,A,L,table = data(n,ds)
    one = 1<<(HEIGHT+64)
    a,b = zip(*([(one,one)]+[weight(expdiff(w,action,g,v),table) for g in range(1,8)]))
    return [I(x*S//sum(b),up(y*S,sum(a))) for x,y in zip(a,b)]


@lru_cache(None)
def trig(n):
    a,r = I(1),I(2).sqrt()/2
    c = (a,r,I(0),-r,-a,-r,I(0),r)
    return [([c[power(n,g,h)] for h in ids(n)],
             [c[(power(n,g,h)-2)%8] for h in ids(n)]) for g in ids(n)[1:]]


def abs_low(v):
    return max(0,v.lo,-v.hi)


def modes(n,q):
    for u,v in trig(n):
        a,b = abs_low(dot(q,u)),abs_low(dot(q,v))
        yield isqrt(a*a+b*b)*R//S


def integral(x):
    if x.has_int():
        assert x.lo>(x.hi//S-1)*S
        return x.hi//S


def grams(n,q):
    mass = [list(q)]+[[q[j] for j in r] for r in actions(n)]
    return [[integral(sum(a*b/c for a,b,c in zip(u,v,q))) for v in mass] for u in mass]


def ordinary_bounds(n,ds,N,limits):
    m = []
    for j in range(1,8):
        x = min((j*R*R-dot(limits,row))//(8*R) for row in subsets(n,j))
        m.append(max(x,j*m[-1]//(j-1) if j>1 else 0))
    if m[-1]>=R:
        return None
    m.append(R)
    top = []
    for j in range(1,9):
        # AM-GM on the 8-j smallest dimensions
        t = up(logbound(I(N)/((8-j)**(8-j))),j)
        if m[j-1]:
            t = min(t,logbound(I(j*R)/m[j-1]))
        top.append(t)
    low = -logbound(I(R-m[-2])/R)
    if min(top)<low:
        return None
    v = max(7*dot(x,x)-sum(x)**2 for x in
            product(*[(low-ERR,t+ERR) for t in top[1:]]))
    return up(top[0],B),low,top[1:],up(v,7*B*B)


def match(n,ds,v,H,even=True):
    w,action,A,L,table = data(n,ds)
    q = probabilities(n,ds,v)
    T = grams(n,q)
    if any(None in row for row in T):
        return []
    limits = []
    for (d,t),y in zip(ds,modes(n,q)):
        # d |phat|^2 + sqrt(d) |qhat| <= 2 for even d
        if y*y*d>(4 if d%2==0 else 1)*R**2:
            return []
        limits.append(rootinv(d) if d%2 else
                      isqrt((2*R**2-y*isqrt(d*R**2))//d)+1)
    delta = prod(d for d,t in ds)
    N = delta*H**2
    bounds = ordinary_bounds(n,ds,N,limits)
    if not bounds:
        return []
    high,low,top,V = bounds
    tab,F = grid(),rows(n,ds)
    mom = up(R**2+dot(limits,limits),8*R)
    L = L.copy()
    lim = logbound(I(N))
    lower = [dot(row,v)-2*ERR for row in A]
    result = []
    for u,x in points(L,A,high,V):
        if any(a<b or a<=B-ERR for a,b in zip(u,lower)):
            continue
        t = sorted(u)
        if t[-1]+low>high*B+ERR or any(a+b+2*ERR<t[-1]+low for a,b in zip(t,top)):
            continue
        if 8*(t[-1]+low)-sum(t)>lim+15*ERR:
            continue
        if not coarse(u,t[-1],mom,tab,F):
            continue
        r = tuple(dot(row,x) for row in zip(*L))
        h = moments(n,w,action,table,r,delta,even)
        if not h or H%h:
            continue
        p = probabilities(n,ds,r)
        if any(a>b for a,b in zip(modes(n,p),limits)):
            continue
        M = grams(n,p)
        if any(a is None or (a-b)%2 or a<b
               for row,col in zip(M,T) for a,b in zip(row,col)):
            continue
        if any(integral(sum(x*q[j]/y for x,y,j in zip(p,q,perm))) is None
               for perm in actions(n)):
            continue
        result.append((r,h))
    return result
