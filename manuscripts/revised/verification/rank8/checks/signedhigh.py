"""Signed spectra in discriminant at least 13. No dimension tables are input."""
from fractions import Fraction as F
from math import gcd, isqrt, lcm
from integral import divisors
from highpu import fundamental
from puquadratic import sf


def at_least(x, a, b):
    # sqrt(a)+sqrt(b) >= x
    w = x*x - a - b
    return w <= 0 or w*w <= 4*a*b


def fieldtest():
    for c in range(13, 80):
        if not fundamental(c):
            continue
        y = 1
        while isqrt(c*y*y+4)**2 != c*y*y+4:
            y += 1
        T = isqrt(c*y*y+4)
        R, h = F(T+2,T-2), F(T*T,T*T-4)
        def ok(x, r):
            return (x*x <= F(4,c)*(r + F(2,c)*h)
                    and at_least(x, F(gcd(c,4),c)*r, F(4*gcd(c,2),c*c)*h))
        assert not ok(F(1), 3*R)
        if ok(F(1,2), 2*R):
            yield c, T, sf(T+2)


def statics():
    for c, v, wmax, gamma in [(24,10,F(1,4),F(1,5)), (28,16,F(3,14),F(3,16))]:
        h = F(v*v,v*v-4)
        R = F(v+2,v-2)
        # First index one or both indices >=2.
        for first in (1,2):
            for f in range(4,7):
                for g in range(f,10):
                    x = 1-F(1,f)-F(1,g)
                    minimum = (wmax*wmax/R + (x-wmax)**2/(h+h*gamma**2/2)
                               if first == 1 else x*x/(2*h+h*gamma**2/2))
                    if minimum > F(4,c):
                        continue
                    # Product B_e B_i B_j modulo squares, absolute
                    # discriminant at a possible equal-length pair.
                    disc = [1]
                    if f == g:
                        disc += [abs(d) for d in range(-f,f+1)
                                 if abs(d)>1 and fundamental(d) and 2*f % d == 0]
                    for b in (1, sf(v+2)):
                        for d in disc:
                            if sf(c*f*g*d*b) == 1:
                                yield c, first, f, g, b, d


def trace_gcd(d, T, B, C):
    assert d % B == 0
    b = isqrt(d*(T-2)//B)
    assert b*b*B == d*(T-2)
    return gcd(d//B, b, C*(T-2))


def two_more():
    # At 24 the first mass is 1/4 or 5/18. Set t+w_J=N/R.
    T = [2,10]
    for _ in range(99):
        T.append(10*T[-1]-T[-2])
    B = [3 if i%2 else 1 for i in range(len(T))]
    C = [isqrt((v+2)//b) for v,b in zip(T,B)]
    assert C[100] > 4*36**3*(6*10**8)**4
    counts = [0,0,0]
    for n in range(3,100):
        for e in range(n):
            if C[n] >= 12000*C[e]:
                continue
            for q in range(1, (12000*C[e]-1)//C[n]+1):
                if q*B[e] % B[n]:
                    continue
                a = q*q*B[e]//B[n]
                if a*a+1 >= a*T[n-e]:
                    break
                d = a*(T[n-e]-2)
                gs = trace_gcd(d, T[e], B[e], C[e])
                for i,I,N,R in ((1,8,1,3), (2,36,11,36)):
                    for l in divisors(gcd(I*gs, R*C[e])):
                        counts[0] += 1
                        for j in range(2,n):
                            if (e+i+j)%2 or l*B[e] % B[j] or l*l*B[e] == B[j]:
                                continue
                            k, rem = divmod(R*(C[e]+l*C[j]),N)
                            if rem or k % lcm(q, l, 4, 6, I) or k >= 40000*C[e]:
                                continue
                            counts[1] += 1
                            # Omit even the nonnegative energy at E.
                            lhs = 6*I*I*(2*(T[n]-2)*q*q*B[j]+l*l*(T[j]-2)*B[n])*B[i]
                            rhs = k*k*B[j]*B[n]*(I*I*B[i]-6*(T[i]-2))
                            if lhs <= rhs:
                                counts[2] += 1
    return counts


def run():
    print("Signed spectra with at least two supplementary pairs in high discriminant")
    print("  fields", list(fieldtest()))
    print("  static lengths", list(statics()))
    print("  at 24, divisors, integral scales, energy", two_more())


if __name__ == "__main__":
    run()
