"""Odd norm in degree six. All bounds are rounded outwards.

Integer codegree constraints precede the cubic lattice enumeration.
The two recovered orders are identified in the paper.
"""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import gcd, isqrt, lcm, prod

from cubic import Cubic
from integral import factors, divisors
from manyorbits import square_part


def fourier(weights, j):
    """Squared absolute value for frequency j on Z/6."""
    twice_cos = (2, 1, -1, -2, -1, 1)
    return sum(x*y*twice_cos[j*(i-k) % 6] for i,x in enumerate(weights)
               for k,y in enumerate(weights)) // 2


def forms(M):
    indices = [i for i in range(6) if M >> i & 1]
    for choices in product((1,2,4) if len(indices) <= 3 else (4,),
                           repeat=len(indices)):
        if max(choices) == 4:
            weights = [0]*6
            for i,t in zip(indices, choices):
                weights[i] = t
            yield (sum(choices), fourier(weights,3),
                   4*fourier(weights,2), 4*fourier(weights,1))


FORMS = [set(forms(M)) if M else set() for M in range(64)]
T = 10**10


def bound(d, b, w, eps2=0):
    """Upper bound for the product of the six formal codegrees."""
    s = 1-w
    a = lcm(d,b)
    A2, B2, C2 = F(1,d)-3*eps2, F(1,b), F(1,a)
    assert A2 >= 0

    def costs(i, x):
        return {j:isqrt(int(j*x*T*T))+1
                for j in {v[i] for R in FORMS for v in R}}

    A, B, C = costs(1,A2), costs(2,B2), costs(3,C2)
    lower = [0] + [max(0, max((int(z*s*T)-A[i]-B[j]-C[k])//24
                               for z,i,j,k in R)) for R in FORMS[1:]]
    shifts = (2,) if d%8 == 1 else ((1,3) if b >= 31 else (1,))
    answers = []
    for t in shifts:
        W = lower.copy()
        for M in range(63,0,-1):
            larger = (M | (M << t) | (M >> (6-t))) & 63
            y = W[larger]
            W[M] = max(W[M], y*y//(8*T+2*y))
        R = [0]
        for j in range(1,7):
            v = min(W[M] for M in range(1,64) if M.bit_count() == j)
            R.append(max(v, j*R[-1]//(j-1) if j > 1 else 0))
        assert all(x<y for x,y in zip(R,R[1:]))
        answers.append(T**6//prod(y-x for x,y in zip(R,R[1:])))
    return max(answers)


def disc(d,b):
    return d*b*b*lcm(d,b)**2


def norms(d,b,delta,fg,M,U,w):
    """Minimum valuation with the right parity, then all multiples."""
    D = disc(d,b)
    n = lcm(D,M)
    if n > U or 2*D > w*U:
        return
    parity = dict(factors(D*fg//delta))
    N = 1
    for p,v in factors(n):
        step = 6//((2 if d%p == 0 else 1)*(3 if b%p == 0 else 1))
        u = ((v+step-1)//step)*step
        if (u-parity.get(p,0)) % 2:
            if step%2 == 0:
                return
            u += step
        N *= p**u

    def multiples(x, primes):
        if not primes:
            j = 1
            while x*j**6 <= U:
                if gcd(j,b) == 1 and 2*D <= w*x*j**6:
                    yield x*j**6
                j += 2
            return
        while x <= U:
            yield from multiples(x,primes[1:])
            x *= primes[0]**2
    yield from multiples(N,[p for p,v in factors(b)])


def parameters():
    for d in range(5,500,4):
        if any(v>1 for p,v in factors(d)):
            continue
        for b in range(7,128):
            if any(not (p%3 == 1 and v == 1 or p == 3 and v == 2)
                   for p,v in factors(b)):
                continue
            R = bound(d,b,F(1,3))
            if R < 6*disc(d,b):
                continue
            assert R < 160**6
            for f in range(7,160,2):
                if f**6 > R:
                    break
                for g in range(f,160,2):
                    M = lcm(f,g)**6
                    if M > R:
                        continue
                    w = F(1,f)+F(1,g)
                    U = bound(d,b,w)
                    for delta in divisors(gcd(f,g)) if f == g else [1]:
                        if square_part(delta)[0] == delta:
                            for N in norms(d,b,delta,f*g,M,U,w):
                                yield d,b,delta,(f,g),w,N
            for r in range(1,160**2//9+1):
                if square_part(r*(r+4))[0] != d:
                    continue
                B,C = square_part(r+4)
                step = d//B
                for k in range(step,160,2*step):
                    fg = B*k*k
                    if fg**3 > R:
                        break
                    w = F(C,k)
                    eps2 = w*w*F(r,r+4)
                    if w>F(1,3) or 3*d*eps2>1 or d%8 == 5 and w*r>=7:
                        continue
                    U = bound(d,b,w,eps2)
                    for N in norms(d,b,d,fg,fg**3,U,w):
                        yield d,b,d,(r,B,k),w,N

def denominators(d,b,N,i):
    den = extra = 1
    for p,n in factors(N):
        e = 3 if b%p == 0 else 1
        h = e*(n+3*i*(d%p == 0))//6
        den *= p**((h+e-1)//e)
        if e == 3:
            extra *= p**((-h)%3)
    return den,extra


def points(K,P,low,high,extra):
    b = K.c
    R = isqrt(4*P//(3*b))
    for j in range(-R,R+1):
        for k in range(-R,R+1):
            if b*(j*j-j*k+k*k)>P:
                continue
            t = K.m*(j+k)
            for z in range(low+(t-low)%3,high+1,3):
                i = (z-t)//3
                x = (i+k*K.r1[0],j+k*K.r1[1],-k)
                if K.norm(x)%extra == 0:
                    yield x


def scale(x,c):
    return tuple(t*c for t in x)


def add(x,y):
    return tuple(a+b for a,b in zip(x,y))


def positive(K,x):
    return K.tr(x)>0 and K.tr(K.adjoint(x))>0 and K.norm(x)>0


def parity(x):
    return tuple(t%2 for t in x)


def survivors(d,b,delta,f,w,N):
    K = Cubic(b)
    H,I = denominators(d,b,N,0)
    J,L = denominators(d,b,N,1)
    assert J%H == 0 and (2*J)**6%N == 0
    trace = H*(1-w)
    if trace.denominator != 1:
        return
    by_class = {}
    for y in points(K,J*J//(d*lcm(d,b)),-(J//d),J//d,L):
        if y > (0,0,0):
            by_class.setdefault(parity(y),[]).append((y,scale(K.mul(y,y),-d)))
    goal = (2*J)**6//N
    loss = f[0]*w if len(f)==3 and d%8==5 else 0
    for u in points(K,H*H//b,int(trace),int(trace),I):
        if not positive(K,u):
            continue
        x = scale(u,J//H)
        x2 = K.mul(x,x)
        for y,negative in by_class.get(parity(x),()):
            z = add(x2,negative)
            if K.norm(z) != goal or not positive(K,z):
                continue
            if K.sigma(x)==x and K.sigma(y)==y:
                continue
            # Trace of sigma(p)^2/p, either orientation in the cubic field.
            g,h = x,scale(y,1 if d%8==1 else -1)
            for j in (1,2):
                g,h = K.sigma(g),K.sigma(h)
                t0 = K.mul(x,add(K.mul(g,g),scale(K.mul(h,h),d)))
                t1 = scale(K.mul(y,K.mul(g,h)),-2*d)
                mom = F(K.tr(K.mul(add(t0,t1),K.adjoint(z))),goal*J)
                m = mom-1+w+loss
                if m==7 or m==5 and len(f)==2 and f[0]==f[1]:
                    yield x,y,J,j,int(m)


def run():
    profiles = Counter()
    orbits = Counter()
    for data in parameters():
        d,b,delta,f,w,N = data
        profiles[d,b,delta,f] += 1
        K = Cubic(b)
        for x,y,J,j,m in survivors(*data):
            cycle = []
            for i in range(3):
                cycle.append((x,max(y,scale(y,-1))))
                x,y = K.sigma(x),K.sigma(y)
            rep = min(cycle)
            orbits[d,b,delta,f,N,J,j,m,rep] += 1
    print("Odd sextic profiles and norms",len(profiles),sum(profiles.values()))
    assert len(orbits)==2 and set(orbits.values())=={3}
    for key in sorted(orbits):
        print("Odd sextic orbit",key)


if __name__ == "__main__":
    run()
