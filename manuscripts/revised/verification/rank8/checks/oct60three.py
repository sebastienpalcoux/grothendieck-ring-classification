"""Multiplicity and two matrix congruences in the octic field of conductor 60.

All local matrix entries have scale 16.  Fourier variables a,b,k,l,f,g,m
have scale 8, so the five costs have scale 64.  A Gaussian dyadic unit
quotient is computed modulo 512, enough for products of two matrix entries
tested modulo 2.
"""
from functools import lru_cache
from itertools import product
from math import isqrt

MOD = 512
ix = range(8)
sg = (1,-1,1,-1)
co = (1,0,-1,0)
tests = ((2,3,6),(3,1,2),(1,1,0))
zero = (0,)*4


def row(x,y):
    return tuple((x[i//2],(-1)**i*y[i//2]) for i in ix)


def roll(x,j):
    return x[j:]+x[:j]


def translate(w,j,h):
    return tuple((a,h*b) for a,b in roll(w,2*j))


def orbit(*rows):
    # Translate simultaneously by the odd diagonals, up to one overall sign.
    out = set()
    for j,h in product(range(4),(1,-1)):
        z = tuple(translate(w,j,h) for w in rows)
        neg = tuple(tuple((-a,-b) for a,b in w) for w in z)
        out.add(max(z,neg))
    return out


def ratio(w):
    u,v = w[0]
    n = u*u+v*v
    d = n&-n
    e = pow(n//d,-1,MOD)
    def divide(a):
        assert a%d==0
        return a//d*e%MOD
    return tuple((divide(a*u+b*v),divide(b*u-a*v)) for a,b in w)


def square(q):
    a,b = q
    return (a*a-b*b)%MOD,2*a*b%MOD


def matrices(r,v,f):
    # r=2r15, v=v15 and f=v5.  The second real odd sign has zero expectation.
    c = row(tuple(2+2*r*x for x in co),(1,)*4)
    b = tuple(2*(1+2*v*co[i//2]+f*sg[i//2]) for i in ix)
    q = tuple(2*(1+2*co[i//2]+sg[i//2]-(-1)**i*(1+sg[i//2])) for i in ix)
    return (c,tuple(roll(b,-i) for i in range(0,8,2) for _ in range(2)),
            tuple(tuple(q[2*((j//2-i//2)%4)+(i^j)%2] for j in ix) for i in ix))


def filters(r,v,f):
    c,B,Q = matrices(r,v,f)
    pairs = tuple((2*j,2*j+1) for j in range(4))
    common = pairs if v else ((0,1,4,5),(2,3,6,7))
    def matrix(t,M):
        return tuple(sum(M[j][i] for j in t) for i in ix)
    def coeff(t,M,l):
        return tuple(x*y for x,y in zip(matrix(t,M),M[l]))
    V = tuple(coeff(t,B,l) for t in common for l in ix)
    D = tuple(coeff(t,Q,l) for t in common for l in ix)
    extra = tuple(coeff(t,Q,l) for t in pairs+((0,4),(2,6)) for l in ix)
    def dot(w,x):
        return sum(a*b for a,b in zip(w,x))
    def good(w):
        d = []
        for (x,y),(a,b) in zip(w,c):
            e = pow(a*a+b*b,-1,MOD)
            d.append(((x*a+y*b)*e%MOD,(y*a-x*b)*e%MOD))
        u,z = zip(*d)
        if any(dot(t,u)%256 or dot(t,z)%256 for t in V+extra):
            return False
        # Reduction of an integral Gaussian number sends i to 1.
        s = tuple(a+b for a,b in d)
        t = tuple(sum(square(h)) for h in d)
        return all((dot(A,s)-dot(E,t))%MOD==0 for A,E in zip(D,V))
    return good


def possibilities(limit):
    # x,y are the four real and alternating imaginary ordinates.
    a0,k0,l0,f0,m0 = (64*h for h in limit)
    def pairs(t):
        for i in range(-isqrt(t),isqrt(t)+1):
            for j in range(-isqrt(t-i*i),isqrt(t-i*i)+1):
                yield i,j
    real,imag = [],[]
    for k in range(0,isqrt(k0)+1,2):
        for a,b in pairs(a0):
            if (k+2*a)%4 or (k+2*b)%4:
                continue
            x = tuple((k*h+2*d)//4 for h,d in zip(sg,(a,b,-a,-b)))
            # The real part of 16V2 on the off-induction rows in the last case.
            real.append((x,(a,b,-a,-b),(a*a+b*b,k*k)))
    for l,m in product(range(-isqrt(l0),isqrt(l0)+1),range(-isqrt(m0),isqrt(m0)+1)):
        if (l+m)%2:
            continue
        for f,g in pairs(f0):
            if (l+m+2*f)%4 or (l-m+2*g)%4:
                continue
            y = tuple((l+m*h+2*d)//4 for h,d in zip(sg,(f,g,-f,-g)))
            imag.append((y,(l*l,f*f+g*g,m*m)))
    return real,imag


@lru_cache(None)
def rows(limit):
    # k may be taken nonnegative.  No orientation of a translate is preferred.
    known = set()
    out = []
    real,imag = possibilities(limit)
    sizes = {}
    cap = tuple(64*h for h in limit)
    for (x,a,c),(y,h) in product(real,imag):
        cost = c+h
        mask = tuple(bool(x) for x in cost)
        if mask not in sizes:
            sizes[mask] = len(orbit(row(x,y)))
        n = sizes[mask]
        if any(n*b>d for b,d in zip(cost,cap)):
            continue
        vals = tuple(i*i+j*j for i,j in zip(x,y))
        if not vals[0] or len({v&-v for v in vals})!=1:
            continue
        w = row(x,y)
        group = orbit(w)
        key = max(group)
        if key in known:
            continue
        known.add(key)
        assert n==len(group)
        out.append((w,a,cost,group))
    return out


def keep(limit,good):
    return tuple((w,a,h,M) for w,a,h,M in rows(limit)
                 if all(good(z) for z, in M))


def maximum(limit,R):
    # A cosine and its translates represent the pair of conductor twenty.
    wt = row(zero,(1,0,-1,0))
    data = set()
    for w,a,h,M in R:
        k = len(orbit(w,wt))
        assert 8%k==0
        data.add((tuple(len(M)*b for b in h),8*len(M)//k))
    @lru_cache(None)
    def visit(left):
        if not any(left):
            return 0
        j = next(i for i,b in enumerate(left) if b)
        best = -10000
        for c,val in data:
            if c[j] and all(a<=b for a,b in zip(c,left)):
                best = max(best,val+visit(tuple(b-a for a,b in zip(c,left))))
        return best
    return visit(tuple(64*b for b in limit))


def entry(w,j,k,t):
    # Contribution of a column w to v_j^t M diag(t) M^* e_k.
    a,b = w[2*j]
    c,d = w[2*j+1]
    x,y = w[k]
    r,s = t
    return ((a+c)*x+(b+d)*y)*r-((b+d)*x-(a+c)*y)*s


def signature(W,V):
    # The sums over complete orbits in the second identity are real.
    out = [0]*4
    for w,v in zip(W,V):
        d = ratio(w)
        for t,(g,j,k) in enumerate(tests):
            out[t] += entry(w,j,k,square(d[g]))-entry(v,j,k,d[g])
        g,j,k = tests[0]
        out[3] -= entry(v,j,k,square(d[g]))

    return tuple(x%MOD for x in out)


def together(a,b):
    return tuple((x+y)%MOD for x,y in zip(a,b))


def induction():
    c,B,Q = matrices(1,0,1)
    W = tuple(translate(c,-(i//2)%4,(-1)**i) for i in ix)
    V = tuple(tuple((v,0) for v in b) for b in B)
    a,b,c,d = signature(W,V)
    g,j,k = tests[0]
    for w,q in zip(W,Q):
        d += (q[2*j]+q[2*j+1])*q[k]*sum(ratio(w)[g])
    return a,b,c,d%MOD


def signatures(limit,R,positive):
    goal = tuple(64*x for x in limit)+(64,)
    data = set()
    for w,a,h,M in R:
        choices = [(0,0)]
        if positive and any(a):
            choices = [(i,j) for i,j in product(range(-8,9),repeat=2)
                            if i*i+j*j<=64]
        for i,j in choices:
            v = row(a if positive else zero,(i,j,-i,-j))
            paired = orbit(w,v)
            cost = tuple(len(paired)*x for x in h+(i*i+j*j,))
            if any(x>y for x,y in zip(cost,goal)):
                continue
            data.add((cost,signature(*zip(*paired))))
    @lru_cache(None)
    def visit(left):
        if not any(left[:5]):
            return {(0,0,0,0)}
        j = next(i for i,b in enumerate(left) if i<5 and b)
        ans = set()
        for cost,v in data:
            if cost[j] and all(a<=b for a,b in zip(cost,left)):
                new = tuple(b-a for a,b in zip(cost,left))
                ans.update(together(w,v) for w in visit(new))
        return ans
    return visit(goal)


def run():
    if not __debug__:
        raise SystemExit('Use Python without -O or PYTHONOPTIMIZE')
    counts = []
    for r,f in ((0,1),(1,1),(2,1),(1,-1),(2,-1)):
        limit = (4+2*r-2*r*r,2+2*f,0,1,2)
        R = keep(limit,filters(r,1,f))
        counts.append((len(R),maximum(limit,R)))
    assert counts==[(6,18),(4,18),(4,14),(3,16),(2,12)]
    print('Multiplicity rows and bounds in eighths',counts)
    parts = []
    sizes = []
    for limit in ((2,4,0,1,2),(0,4,2,1,2),(2,0,4,1,2),(2,0,0,1,2)):
        R = keep(limit,filters(1,0,1))
        S = signatures(limit,R,not parts)
        parts.append(S)
        sizes.append((len(R),len(S)))
    assert sizes==[(12,74),(16,11),(26,7),(8,4)]
    print('Rows and residue lists',sizes)
    x,y,u,v = parts
    lhs = {together(a,b) for a,b in product(x,y)}
    rhs = {tuple(-k%MOD for k in together(induction(),together(a,b)))
           for a,b in product(u,v)}
    assert not lhs&rhs
    print('Conductor 60, multiplicity three: both checks passed.')


if __name__=='__main__':
    run()
