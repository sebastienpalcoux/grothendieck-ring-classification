"""Joint first, second and third rotations in full degree."""

from functools import lru_cache
from math import isqrt, prod
from octic import (factors, ids, quadratic, cyclic, mult, fields,
                   R, ROOT2, rootinv, data, up, subsets)


@lru_cache(None)
def log3(p):
    # Same least primitive root convention as octic.log2.
    if p in (0,2):
        return 1 if p==0 else 3   # 3 = -5^3 modulo 32
    a = next(x for x in range(2,p) if
             all(pow(x,(p-1)//q,p)!=1 for q,v in factors(p-1)))
    c = 1
    for j in range(p-1):
        if c==3:
            return j%8
        c = c*a%p
    raise AssertionError(p)


def characters(n,ds):
    if n==2:
        yield tuple(quadratic(d) for d,t in ds)
        return
    for A in cyclic(n):
        if n==8:
            seq = tuple(mult({},A,i) for i in range(1,8))
        else:
            B = quadratic(ds[0][0])
            seq = tuple(mult(mult({},A,i),B,j) for i,j in ids(n)[1:])
        if tuple(map(data,seq))==ds:
            yield seq


def phase(A):
    if 3 in A:
        return None
    return sum(u*log3(p) for p,u in A.items())%8


def profiles():
    for n,ds,h,k in fields():
        if k is not None:
            assert k*k*prod(d for d,t in ds)<2**40
            continue
        seq = list(characters(n,ds))
        assert len(seq)==1
        modes = {tuple(map(phase,A)) for A in seq}
        for m in sorted(modes):
            yield n,tuple((d,t,u) for (d,t),u in zip(ds,m))


def absolute(*args):
    # Upper bound on R |sum a_j zeta^t_j| for integer a_j.
    v = 0
    for a,i in args:
        for b,j in args:
            w = (i-j)%8
            if w%2:
                c = a*b*(1 if w in (1,7) else -1)
                v += c*(ROOT2+(c>0))
            elif w%4==0:
                v += 2*R*a*b*(1 if w==0 else -1)
    return isqrt(v*R//2)+1


def H(d,t,a,b,c=0,u=0):
    # R times the cost without the conductor. First coefficient a+c*zeta^u.
    if d%2==0:
        return max(absolute((a,0),(c,u)),2*R*abs(b))
    return max(absolute((a,0),(c,u),(b,t)),
               up(absolute((-a,0),(-c,u),(2*b,t)),2),R*abs(b))


@lru_cache(None)
def joint(d,t,u,a,b,c):
    if u is None:
        assert d%3==0 and d%9
        j = max(H(d,t,a,b),up(3*abs(c)*R,2))
    else:
        j = max(abs(c)*R,H(d,t,a,b,c,u),up(H(d,t,-a,-b,3*c,u),3))
    return up(j*rootinv(d),R)


TESTS = ((14,8,10),(26,10,10),(21,9,10),(17,9,10),(2,1,1),(14,10,10),
         (18,9,10),(3,1,1),(16,9,10),(15,7,10),(24,13,10),(28,8,10),
         (24,17,10),(15,8,10),(18,10,10),(19,9,10))


def bound(ds):
    # Give the two positions a total allowance of 10^(-10).
    return max(((a+b+c)*R-sum(joint(*s,a,b,c) for s in ds))//(8*c)-100
               for a,b,c in TESTS)


def run():
    a = []
    for n,ds in profiles():
        v = bound(ds)
        # Lower bound for the next reciprocal, using the first two positions.
        m = min((2*R*R-sum(s*rootinv(d) for s,(d,t,u) in zip(w,ds)))//(8*R)
                for w in subsets(n,2))-1
        a.append((n,tuple(d for d,t,u in ds),v*10000//R,m*2**16//R))
    assert len(a)==19 and sum(v>1430 for n,d,v,m in a)==3
    assert all(v>230 and m>=335 for n,d,v,m in a)
    print("Full degree third rotation",len(a),sum(v>=1429 for n,d,v,m in a))
    for n,d,v,m in a:
        print(n,d,v,m)


if __name__=='__main__':
    run()
