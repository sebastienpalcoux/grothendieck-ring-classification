"""Cubic dimensions with a noncommutative ordinary ring.

Input consists of four simplest cyclic cubic fields and the trace-height
bound proved in the paper. Each returned tuple has coordinates (c,Z,L,f,b).
"""

from math import gcd, isqrt
from fractions import Fraction as Q


def divisors(n):
    """Trial division. The input has already passed three gcd tests."""
    assert n > 0
    d, p = [1], 2
    while p*p <= n:
        if n % p == 0:
            powers = [1]
            while n % p == 0:
                powers.append(powers[-1]*p)
                n //= p
            d = [i*j for i in d for j in powers]
        p += 1 if p == 2 else 2
    return d if n == 1 else d+[i*n for i in d]


class Cubic:
    """Arithmetic in the integral basis 1,r,r^2."""

    def __init__(self, c):
        self.c = c
        self.p = 3 if c == 9 else c
        self.m = {7:-1, 9:0, 13:1, 19:2}[c]
        m = self.m
        self.one = (1,0,0)
        self.r = (0,1,0)
        self.U = (0,0,1)
        self.r1 = (m+2,m,-1)      # -(1+r)/r
        self.V = self.mul(self.r1,self.r1)
        assert self.sigma(self.sigma(self.r1)) == self.r
        assert self.mul(self.r,self.r1) == (-1,-1,0)
        assert self.norm(self.U) == self.norm(self.V) == 1
        pi = (2,1,0) if c==9 else (1,1,1)
        den = self.V if c==9 else self.U
        self.rays = [self.one,pi,self.mul(self.mul(pi,pi),self.adjoint(den))]
        assert [self.norm(z) for z in self.rays] == [1,self.p,self.p**2]

    def mul(self, x, y):
        a,b,c = x
        u,v,w = y
        m = self.m
        # Reduce degree four first and then degree three.
        x4 = c*w
        x3 = b*w+c*v+m*x4
        return (a*u+x3, a*v+b*u+x4+(m+3)*x3, a*w+b*v+c*u+(m+3)*x4+m*x3)

    def sigma(self, x):
        return tuple(x[0]*a+x[1]*b+x[2]*c
                     for a,b,c in zip(self.one,self.r1,self.V))

    def tr(self, x):
        return 3*x[0]+self.m*x[1]+(self.m**2+2*self.m+6)*x[2]

    def adjoint(self, x):
        y = self.sigma(x)
        return self.mul(y,self.sigma(y))

    def norm(self, x):
        n,u,v = self.mul(x,self.adjoint(x))
        assert u==v==0
        return n

    def shapes(self, bits, multiplier=1, full=False):
        # b/100 < r < (b+1)/100. The two exponents give lower
        # bounds 2^u and 2^v on the principal values of U^4,V^4.
        b,u,v = {7:(124,2,6),9:(187,7,4),13:(265,11,3),19:(350,14,2)}[self.c]

        def poly(x):
            return x**3 - 100*self.m*x*x - 10000*(self.m+3)*x - 10**6

        assert poly(b)<0<poly(b+1)
        assert b**8>2**u*100**8 and (b+101)**8>2**v*(b+1)**8
        Ui = self.one
        for i in range((4*bits-1)//u+1):
            units = Ui
            for k in range((4*bits-1-u*i)//v+1):
                for j,base in enumerate(self.rays):
                    if j==0 and i==0:       # need x>0 in the selected sector
                        continue
                    Z = self.mul(base,units)
                    A = self.tr(Z)
                    if A >= 1<<bits:
                        continue
                    C = self.p**j
                    z1 = self.sigma(Z)
                    z12 = self.mul(z1,self.sigma(z1))
                    B = self.tr(z12)
                    numerators = (B*B-3*A*C, A*A*B-9*A*C,
                                  self.tr(self.mul(z12,self.mul(z1,z1)))-A*C)
                    top = gcd(*numerators)
                    if top*multiplier <= C*A:
                        continue
                    assert top % C == 0
                    shape = Z,A,B,C,top//C
                    if full:
                        yield shape+(tuple(t//C for t in numerators),)
                    else:
                        yield shape
                units = self.mul(units,self.V)
            Ui = self.mul(Ui,self.U)


def spectra(c, bits):
    K = Cubic(c)
    n, results = 0,set()
    for Z,A,B,C,g in K.shapes(bits):
        n += 1
        for L in divisors(g):
            if L<=A or (C!=1 and L%K.p) or L**3 % (C*c*c):
                continue
            N = L**3//C
            s = Q(A,L)
            if (1-s)*N < 5*c*c or c*(A*A-3*B)>L*L:
                continue
            for m in range(4,13):  # smaller codegree
                for weight in (1,2):
                    residual = 1-s-Q(weight,m)
                    if residual <= 0:
                        continue
                    large = (3-weight)/residual
                    if large.denominator!=1 or large<m:
                        continue
                    f,b = (m,int(large)) if weight==1 else (int(large),m)
                    if isqrt(N*f)**2 == N*f:
                        results.add((Z,L,f,b))
    print(f"Cubic {c}: {n} primitive elements with gcd above the trace")
    for Z,L,f,b in sorted(results):
        print(f"  Z={Z}, L={L}, f={f}, b={b}")
    return results


def run():
    for c in (7,9,13,19):
        spectra(c,360)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    run()
