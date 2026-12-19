"""Odd quartic norm, allowing two distinct orbits of four rows.

The finite enumeration of positive d-numbers is shared with the
matrix case. The all-ones component and three Fourier coefficients
of the vacuum orbit bound every field and every scale.
"""

from collections import Counter
from functools import lru_cache
from fractions import Fraction as Q
from itertools import chain, combinations_with_replacement
from math import gcd, isqrt, lcm, prod

from integral import factors, divisors
from quartic_field import (Field, ONE, ZERO, scale, plus, minus, sphere,
                           integral_basis, rays, squarefree, square_root,
                           galois_units, Dimension, fourier_num)


def conductors():
    for d in range(5,2000,4):
        if any(p%4!=1 or v!=1 for p,v in factors(d)):
            continue
        for b in range(d if d%8==1 else 3*d,2000,4*d):
            if squarefree(b):
                yield d,b,b
    for h in range(15,1200,2):
        if not squarefree(h):
            continue
        for d,b in combinations_with_replacement(divisors(h),2):
            if not 1<d<b or d%4!=1 or b%4!=1 or lcm(d,b)!=h:
                continue
            c = h//gcd(b,d)
            if b<c and any(z%8==5 for z in (d,b,c)):
                yield d,b,c


def steps(ds):
    a,b,c = ds
    if b==c:
        return (1,) if a%8==1 else (2,3)
    h, = [i for i,d in enumerate(ds,1) if d%8==1]
    return (h,)


def sqrtup(v):
    t = 10**12
    return Q(isqrt(int(t*t*v))+1,t)


def bound(ds,s=Q(1,3)):
    d,b,c = ds
    f = steps(ds)
    A = [sqrtup(Q(1,z)) for z in ds]
    if b==c:
        B = [A[0]]+[sqrtup(Q(2,b))]*2
    else:
        B = A
    # Use a generator or its inverse, which give the same bound.
    perm = [i^f[0] for i in range(4)] if len(f)==1 else [2,3,1,0]
    W = [Q(0)]*16
    for M in range(15,0,-1):
        indices = [i for i in range(4) if M>>i & 1]
        j = len(indices)
        if j==2:
            u = (s-B[(indices[0]^indices[1])-1])/2
        elif j==4:
            u = s
        else:
            u = (j*s-sum(A))/4
        larger = M | sum(1<<perm[i] for i in indices)
        y = W[larger]
        W[M] = max(u,y*y/(8+2*y))
    R = [Q(0)]
    for j in range(1,5):
        v = min(W[M] for M in range(1,16) if M.bit_count()==j)
        R.append(max(v,R[-1]*j/(j-1) if j>1 else 0))
    assert all(x<y for x,y in zip(R,R[1:]))
    U = 1/prod(y-x for x,y in zip(R,R[1:]))
    if len(f)==1:
        U = min(U,16*(7+4*s)**2/(s*s-Q(1,ds[f[0]-1]))**3)
    return int(U)


def fields():
    for ds in conductors():
        U = bound(ds)
        delta = prod(ds)
        if U<7*delta:
            continue
        if ds==(13,91,91):
            assert U<17*delta and bound(ds,Q(5,13))<7*delta
            continue
        yield Field(ds),U


def vacuum(K,U):
    cap = U//27+1
    for w,n in rays(K,cap,cap,cap):
        if n>U or n%2==0:
            continue
        z = K.adjugate(w)
        A = z[0]             # trace(1/w) = A/(4n)
        if A**4>=256*n**3*U:
            continue
        if any(K.sign(minus(w,g))<0 for g in K.orbit(w)[1:]):
            continue
        fourier = fourier_num(K,z)
        if any(d*v>18*A*A for d,v in zip(K.ds,fourier)):
            continue
        ratios = galois_units(K,w,z,n)
        J = [(j,K.mul(K.mul(ratios[j],ratios[j]),z)[0]-A)
             for j in steps(K.ds)]
        lo = A//(4*n)+1
        hi = min(3*A//(4*n),isqrt(isqrt(U//n)))
        for h in range(lo | 1,hi+1,2):
            N = n*h**4
            if N%K.disc or (4*n*h-A)*h**3<16*K.disc:
                continue
            if any(d*v>32*(n*h)**2 for d,v in zip(K.ds,fourier)):
                continue
            for j,t in J:
                if t<=28*n*h:
                    E = Dimension(K,scale(w,h),N)
                    assert E.norm_lower()[j]-1==Q(t,4*n*h)
                    yield E,j,Q(t,4*n*h)

@lru_cache(None)
def other_quartics(ds,N,t,j):
    cap = N//27+1
    out = []
    K = Field(ds)
    for w,n in rays(K,cap,cap,cap):
        if N%n:
            continue
        h = Q(K.adjugate(w)[0],4*n)/t
        if h.denominator!=1:
            continue
        h = int(h)
        if N%(n*h**4) or n*h**4%K.disc:
            continue
        if any(K.sign(minus(w,g))<=0 for g in K.orbit(w)[1:]):
            continue
        F = Dimension(K,scale(w,h),n*h**4)
        z = F.norm_lower()[j]-1
        if z<=7:
            out.append((F,z))
    return out


def shorter(E,j,v):
    """Combine rational singles and quadratic pairs with repetitions."""
    K = E.K
    if E.w in K.orbit(E.w)[1:]:
        return
    t = 1-E.s
    top = isqrt(isqrt(E.n))
    rows = []
    for f in range(5,top+1,2):
        if E.n%f**4==0 and Q(1,f)<=t:
            rows.append((1,Q(1,f),0,0,0,f))
    for h in K.axes:
        d = K.ds[h-1]
        for B in divisors(d):
            step = d//B
            for k in range(step,top+1,2*step):
                if E.n%(B*k*k)**2:
                    continue
                for C in range(1,int(k*t)+1):
                    r = B*C*C-4
                    if r<=0 or r*(r+4)%d or not square_root(r*(r+4)//d):
                        continue
                    s = Q(C,k)
                    cost = 2*s*s*r/(r+4)
                    if cost+E.squares[h-1]>Q(1,d):
                        continue
                    rows.append((2,s,s*r if d%8==5 else 0,h,cost,(d,B,k,C)))

    def fill(start,n,t,v,Y,qs):
        if n==0:
            if t==0 and v in (3,5,7):
                yield int(v),Y
            return
        for i in range(start,len(rows)):
            a,w,z,h,cost,label = rows[i]
            if a>n or w>t or v+z>7:
                continue
            r = list(qs)
            if h:
                r[h-1] += cost
                if r[h-1]>Q(1,K.ds[h-1]):
                    continue
            yield from fill(i,n-a,t-w,v+z,Y+(label,),r)
    yield from fill(0,4,t,v,(),E.squares)


def perron(K,E,j,v):
    for F,z in other_quartics(K.ds,E.n,1-E.s,j):
        if v+z==7 and all((a+b)*d<=1 for a,b,d in zip(F.squares,E.squares,K.ds)):
            D = E if K.sign(minus(E.w,F.w))>0 else F
            if D.w not in K.orbit(D.w)[1:]:
                yield D,7
    for m,pattern in shorter(E,j,v):
        yield E,m


def candidates(D):
    K = D.K
    def form(x,y):
        return D.trace(K.mul(x,y))

    yield ONE
    for x in sphere(integral_basis(K.ds),form,interior=True):
        if K.sign(minus(x,ONE))<=0 or K.sign(minus(K.mul(x,x),scale(ONE,2)))<0:
            continue
        if form(x,ONE)**2>(1-D.s)*(1-form(x,x)):
            continue
        if all(K.sign(minus(x,z))>=0 and K.sign(plus(x,z))>=0
               for z in K.orbit(x)):
            yield x


def total(vecs):
    return tuple(map(sum,zip(*vecs)))


def frames(D,j,m):
    K = D.K
    A = list(candidates(D))
    squares = [K.mul(x,x) for x in A]
    for I in combinations_with_replacement(range(len(A)),m):
        if total([ONE]+[A[i] for i in I])!=D.units[j]:
            continue
        for J in combinations_with_replacement(range(len(A)),(7-m)//2):
            idx = (0,)+I+J+J
            if total([squares[i] for i in idx])!=D.w:
                continue
            V = [A[i] for i in idx]
            if all(total([K.mul(x,K.orbit(x)[i]) for x in V])==ZERO
                   for i in range(1,4)):
                yield tuple(sorted(V))


def run():
    field_count = 0
    vac = Counter()
    pairs = {}
    for K,U in fields():
        field_count += 1
        for E,j,v in vacuum(K,U):
            vac[K.ds] += 1
            for D,m in perron(K,E,j,v):
                pairs[K.ds,D.w,j,m] = D
    print("Odd quartic fields",field_count,"vacuum data",sorted(vac.items()))
    count = 0
    for key,D in sorted(pairs.items()):
        ds,w,j,m = key
        for V in frames(D,j,m):
            count += 1
            print("Odd quartic frame",key,V)
    print("Distinct Perron data",len(pairs),"frames",count)
    assert count==4


if __name__=="__main__":
    run()
