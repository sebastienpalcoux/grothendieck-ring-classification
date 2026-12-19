"""Two fixed Fourier coefficients and three logarithms. No floating point."""

from functools import lru_cache
from fractions import Fraction as Q
from math import isqrt
from pell import fundamental

S = 10**120
LIMIT = 10**30
FIELDS = [(1,3),(1,5),(1,7),(1,11),(1,13),(1,15),(3,15),(5,15)]


def ceil(n,d):
    return -((-n)//d)


def log_small(p,q):
    """Enclose S log(p/q) on [1,2] by the series for twice atanh."""
    assert q <= p <= 2*q
    a,b = (p-q)*S,p+q
    x,y = a//b,ceil(a,b)
    u,v = x,y
    lo,hi = 0,0
    for i in range(1,320,2):
        lo += (2*u)//i
        hi += ceil(2*v,i)
        u = (u*x*x)//(S*S)
        v = ceil(v*y*y,S*S)
    assert 3*S < 3**321
    return lo,hi+1


L2 = log_small(2,1)


def logpoint(n):
    """Bounds for S log(n/S), n a positive integer."""
    p,q,e = n,S,0
    while p > 2*q:
        q *= 2
        e += 1
    while p < q:
        p *= 2
        e -= 1
    a,b = log_small(p,q)
    return a+min(e*t for t in L2), b+max(e*t for t in L2)


@lru_cache(None)
def logunit(s):
    A = fundamental(s)
    assert 2 <= A < 10**6
    r = isqrt((A*A-1)*S*S)
    return logpoint(A*S+r)[0],logpoint(A*S+r+1)[1]


@lru_cache(None)
def logweight(s,c):
    """Enclose S log(1+c/sqrt(s))."""
    x,n = c.numerator,c.denominator
    t = isqrt((x*S)**2//(s*n*n))
    k = t if x>0 else -t-1
    return logpoint(S+k)[0],logpoint(S+k+1)[1]


def subtract(X,Y):
    return X[0]-Y[1],X[1]-Y[0]


def divide(X,Y):
    assert Y[0] > 0
    return (min((X[0]*S)//y for y in Y),
            max(ceil(X[1]*S,y) for y in Y))


def distance(q,X):
    """Enclose S times distance to the nearest integer, X scaled by S."""
    a,b = q*X[0], q*X[1]
    d = min(a%S,(-a)%S)
    return max(0,d-(b-a)),d+(b-a)


def multiplier(X):
    # Only the two final inequalities are used in the certificate.
    a,b = X[0],S
    u,v = 1,0
    while v < 10**50:
        t,r = divmod(a,b)
        a,b = b,r
        u,v = v,t*v+u
    assert v < 10**60 and LIMIT*distance(v,X)[1] < S//10**15
    return v


def values():
    pool = set()
    for x in [1]+list(range(2,201,2)):
        step = max(1,x*x-1)
        for n in range(step,200*x+1,2*step):
            assert n <= 40000
            pool.update((Q(x,n),Q(-x,n)))
    return sorted(pool)


def run():
    pool = values()
    large = [x for x in pool if 4*abs(x) >= 1]
    pairs = [(c,d) for c in large for d in pool]
    pairs += [(d,c) for c in large for d in pool if 4*abs(d)<1]
    print("Pauli logarithms: admissible, large, pairs",len(pool),len(large),len(pairs))
    for a,b in FIELDS:
        s,t = 2*a,2*b
        X,Y = logunit(s),logunit(t)
        q = multiplier(divide(X,Y))
        smallest = S
        for c,d in pairs:
            U = divide(subtract(logweight(s,c),logweight(t,d)),Y)
            smallest = min(smallest,distance(q,U)[0])
        assert smallest > S//10**10
        print("Pauli logarithms",a,b,q,smallest*10**10//S)


if __name__ == "__main__":
    run()
