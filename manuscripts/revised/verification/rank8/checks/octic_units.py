"""Positive units used for the octic trace-one test.

No logarithm or radical is evaluated in floating point. The interval
endpoints are scaled integers. Nonzero powers in the relative bases
are matched with a sign under every field automorphism.
"""

from functools import lru_cache
from itertools import product
from math import isqrt, prod

from integral import factors
from octic import ids, orders, power, up
from quartic_field import (relative_generator, cyclic_data, positive_pell,
                           hnf, square_root, primes)

BITS = 1536
S = 1 << BITS


class I:
    def __init__(self,lo,hi=None):
        self.lo, self.hi = (lo*S,lo*S) if hi is None else (lo,hi)
        assert self.lo<=self.hi

    def __add__(self,y):
        if type(y)==int:
            y = I(y)
        return I(self.lo+y.lo,self.hi+y.hi)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.hi,-self.lo)

    def __sub__(self,y):
        return self+-y

    def __rsub__(self,y):
        return -self+y

    def __mul__(self,y):
        if type(y)==int:
            return I(self.lo*y,self.hi*y) if y>=0 else -(self*(-y))
        if self.lo>=0 and y.lo>=0:
            return I(self.lo*y.lo//S,up(self.hi*y.hi,S))
        v = (self.lo*y.lo,self.lo*y.hi,self.hi*y.lo,self.hi*y.hi)
        return I(min(v)//S,up(max(v),S))

    __rmul__ = __mul__

    def __truediv__(self,y):
        if type(y)==int:
            assert y>0
            return I(self.lo//y,up(self.hi,y))
        assert self.lo>=0 and y.lo>0
        return I(S*self.lo//y.hi,up(S*self.hi,y.lo))

    def sqrt(self):
        return I(isqrt(S*self.lo),1+isqrt(S*self.hi))

    def has_int(self):
        return up(self.lo,S)<=self.hi//S


def ilog(v,bits=48):
    """A strict enclosure for 2^bits log2(v)."""
    def side(x,ceiling):
        assert x>0
        a = x.bit_length()-1-BITS
        if a<0:
            x <<= -a
        else:
            x = up(x,1<<a) if ceiling else x>>a
        for _ in range(bits):
            x = up(x*x,S) if ceiling else x*x//S
            a *= 2
            if x>=2*S:
                x = up(x,2) if ceiling else x//2
                a += 1
        assert S<=x<=2*S
        return a
    lo = side(v.lo,False)
    hi = side(v.hi,True)+1
    assert hi-lo<=2
    return lo,hi


def quadratic(d):
    # This is a success test. An empty list would stop the program.
    x,y = next(positive_pell(d,1<<400))
    assert x*x-d*y*y==4
    z = (I(x)+I(d).sqrt()*y)/2
    return (z,I(1)/z)


def quartic(a,c,alternate=False):
    ds = a,c,c
    x,b,y,z = relative_generator(ds,alternate)
    r,s,t,h,l = cyclic_data(ds,alternate)
    d = 10 if a==40 else a
    assert h*h+l*l==d and r*h==s*d and r*l==t*d
    A = I(d).sqrt()
    Y,Z = (r+s*A).sqrt(), (r-s*A).sqrt()
    u = (x+b*A+y*Y+z*Z)/16
    v = (x-b*A+y*Z-z*Y)/16
    return (u,v,I(1)/u,I(1)/v)


def rank(rows,p):
    rows = [list(r) for r in rows]
    i = 0
    for j in range(4):
        swap = next((t for t in range(i,len(rows)) if rows[t][j]%p),None)
        if swap is None:
            continue
        rows[i],rows[swap] = rows[swap],rows[i]
        k = pow(rows[i][j],-1,p)
        for a in rows[i+1:]:
            if a[j]:
                a[:] = [(x-k*a[j]*y)%p for x,y in zip(a,rows[i])]
        i += 1
    return i


def odd_index(m,p):
    """Detect p-th powers at split primes of the cyclotomic field."""
    rows = []
    for j in range(1,250):
        ell = 1+j*m*p
        if len(factors(ell))!=1 or factors(ell)[0][1]!=1:
            continue
        root = next(v for x in range(2,ell)
                    if (v:=pow(x,(ell-1)//m,ell))!=1
                    and (m!=32 or pow(v,16,ell)!=1))
        z = next(v for x in range(2,ell) if (v:=pow(x,(ell-1)//p,ell))!=1)
        logs = {pow(z,i,ell):i for i in range(p)}
        u = [(2-pow(root,k,ell)-pow(root,-k,ell))%ell
             for k in (pow(3,i,m) for i in range(8))]
        V = [logs[pow(u[(i+4)%8]*pow(u[i],-1,ell),(ell-1)//p,ell)]
             for i in range(8)]
        rows.extend(V[i:i+4] for i in range(4))
        if rank(rows,p)==4:
            return
    raise AssertionError((m,p))


@lru_cache(None)
def cyclo(m):
    assert m in (17,32)

    def sign(x):
        a,b = 2*S,x
        if m==17:
            w = S+b
            for _ in range(7):
                a,b = b,x*b//S-a
                w += b
            return w
        for _ in range(3):
            b = b*b//S-2*S
        return b

    left,right = (186,187) if m==17 else (196,197)
    l,h = S*left//100,S*right//100
    assert sign(l)<0<sign(h)
    while h-l>256:
        u = (h+l)//2
        a = sign(u)
        if abs(a)<128:
            l,h = u-256,u+256
            break
        if a>0:
            h = u
        else:
            l = u
    # Check the two final signs on the exact polynomial.
    def polynomial(x):
        if m==17:
            a,b = 2,x
            w = S+x
            for j in range(2,9):
                a,b = b,x*b-S*S*a
                w = S*w+b
            return w
        b,z = x,S
        for _ in range(3):
            b,z = b*b-2*z*z,z*z
        return b
    assert polynomial(l)<0<polynomial(h)
    x = I(l,h)
    P = []
    for i in range(8):
        P.append(2-x)
        x = x*x*x-3*x
    v = [P[(j+4)%8]/P[j] for j in range(8)]
    size = 0
    for r in v[:4]:
        u,t = ilog(r)
        size += (max(abs(u),abs(t))*694)**2
    assert size<29*(1000*(1<<48))**2
    assert not sum(prod(v[(i+j)%8] for i in range(4)).sqrt()
                   for j in range(8)).has_int()
    for p in primes(220)[1:]:
        odd_index(m,p)
    return v


def pieces(n,ds):
    if n==8:
        c = ds[0][0]
        a,b = ds[3][0],ds[1][0]
        assert c in (17,32)
        yield 4,quadratic(a)
        yield 2,quartic(a,b)
        yield 1,cyclo(c)
    if n==4:
        b,c,f,a = (d for d,t in ds[:4])
        for j in (1,4,5):
            yield j,quadratic(ds[j-1][0])
        if a==40:
            assert (b,c,f)==(5,80,80)
        else:
            r = cyclic_data((a,c,c))[0]
            t = cyclic_data((a,f,f))[0]
            assert square_root(r*t*b)
        yield 2,quartic(a,c)
        yield 3,quartic(a,f,a==40)
    if n==2:
        for i,(d,t) in enumerate(ds,1):
            yield i,quadratic(d)


def basis(n,ds):
    weights = []
    embeddings = [[] for _ in range(8)]
    action = [[] for _ in range(8)]
    for j,v in pieces(n,ds):
        t = len(v)//2
        start = len(weights)
        for i,g in enumerate(ids(n)):
            h = power(n,g,ids(n)[j])
            assert h%(4//t)==0
            for k in range(t):
                u = (h//(4//t)+k)%(2*t)
                embeddings[i].append(v[u])
                action[i].append((start+u%t,1 if u<t else -1))
        weights.extend([t]*t)
    assert len(weights)==7
    return weights,embeddings,action

def expdiff(weights,action,g,v):
    """Exponents of W/gW in the positive fourth roots of the units."""
    u = [x*y for x,y in zip(v,weights)]
    w = u.copy()
    for a,(j,s) in zip(u,action[g]):
        w[j] -= s*a
    assert all(x%2==0 for x in w)
    return tuple(x//2 for x in w)


def trace_filter(embeddings):
    # For each parity vector test the trace of the positive half-power
    # and then the traces of the possible positive fourth roots.
    def monomials(row):
        z = [I(1)]
        for x in row:
            z += [u*x for u in z]
        return [(v.lo>>(BITS-96),up(v.hi,1<<(BITS-96))) for v in z]
    p = [[x.sqrt() for x in row] for row in embeddings]
    half = list(zip(*[monomials(row) for row in p]))
    quarter = list(zip(*[monomials([x.sqrt() for x in row]) for row in p]))
    poss = set()
    for i,h in enumerate(half):
        if up(sum(x for x,y in h),1<<96)>sum(y for x,y in h)>>96:
            continue
        for j,b in enumerate(half):
            low = sum(x*z for (x,y),(z,t) in zip(quarter[i],b))
            high = sum(y*t for (x,y),(z,t) in zip(quarter[i],b))
            if up(low,1<<192)<=high>>192:
                poss.add(tuple(((i>>k)&1)+2*((j>>k)&1) for k in range(7)))
    return poss


def lattice(n,weights,embeddings,action):
    tests = trace_filter(embeddings)
    generators = [i for i,g in enumerate(ids(n)) if sum(g)==1]
    tables = []
    for g in generators:
        axes = [i for i,(j,s) in enumerate(action[g]) if i!=j or s!=1]
        cases = {}
        for z in product(range(4),repeat=len(axes)):
            v = [0]*7
            for k,u in zip(axes,z):
                v[k] = u
            b = expdiff(weights,action,g,v)
            cases[z] = tuple(t%4 for t in b) in tests
        tables.append((axes,cases))
    good = [a for a in product(range(4),repeat=7)
            if all(cases[tuple(a[i] for i in axes)] for axes,cases in tables)]
    return hnf(good+[tuple(4*int(i==j) for i in range(7)) for j in range(7)])
