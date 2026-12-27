"""Signed cubic descent. Only standard-library integer and rational arithmetic."""
from fractions import Fraction as Q
from math import gcd, isqrt
from cubic_r23_units import Field, companions, divisors, scale, shapes

if not __debug__:
    raise SystemExit("Run with assertions enabled (no -O).")

def gap():
    out = []
    for A in range(4,10):
        for C in range(1,(A**3+26)//27):
            if A*A%C or C%8 == 0:
                continue
            for B in range(C,(A*A+2)//3,C):
                if 0 < A*(4*B-A*A) <= 9*C:
                    out.append((A,B,C))
    assert out == [(7,14,7),(9,21,3)]


def rational(f):
    t = Q(3,113)
    x = Q(1,2)-4*t+Q(7,2)*t*t
    assert x > 0 and x*x > 6*t*(1-t)
    c = f.c
    out = []
    for W,A,B,C,d,G in shapes(f,7,None):
        for E in range(c,113,c):
            for M in divisors(E):
                if M <= A or M%d or gcd(*G)%M:
                    continue
                N = M**3//C
                if N%(c*c) or N < 4*c*c or c*(A*A-3*B) > M*M:
                    continue
                rem = E-3-(E//M)*A
                if rem <= 0 or 3*rem > E or E%rem:
                    continue
                F = E//rem
                if isqrt(E**3*N*F)**2 == E**3*N*F:
                    out.append((E,W,M,F))
    print('Rational intrinsic dimension',c,out)
    assert out == {7:[(35,(0,0,1),7,5)], 9:[(36,(0,0,1),9,4)], 13:[]}[c]


def four(f):
    c = f.c
    # If q_m <= 1/24, the bound on H permits this list.
    qmin = Q(1,84) if c == 7 else Q(1,24)
    count = 0
    for W,A,B,C,M,G in companions(f)[0]:
        t = Q(3,4)-Q(A,M)
        R2 = Q(1,c)-Q(A*A-3*B,M*M)
        if M%2 == 0 or min(t,R2) <= 0:
            continue
        y = f.sig(W)
        if min(f.tr(f.mul(f.mul(x,x),f.adj(W))) for x in (y,f.sig(y))) >= 7*M*C:
            continue
        count += 1
        assert t >= Q(1,4) and (t-3*qmin)**2 >= R2
    assert count == {7:2329, 9:1469, 13:497}[c]
    cap = 64 if c == 7 else 16
    hits = [a for a,r in ratios(f,cap)
            if a[0]%2 == 1 and a[1]%2 == a[2]%2 == 0]
    print('Singleton four, companion count and possible ratios',c,count,hits)
    assert len(hits) == (5 if c == 7 else 0)
    for a in hits:
        assert f.tr(a) >= 19 and f.norm((2*a[0]-3, 2*a[1], 2*a[2])) < 0


def ratios(f,cap):
    for z,A,B,C,d,G in shapes(f,cap.bit_length(),None):
        n = A*A*B*B-4*(B**3+A**3*C)-27*C*C+18*A*B*C
        r = isqrt(n)
        assert r > 0 and r*r == n
        for k in range(1,cap//A+1):
            yield scale(z,k),k**3*r


def large(f,cap):
    c = f.c
    pool = list(ratios(f,cap))
    rmax = max(r for a,r in pool)
    bits = (rmax**2*(1+rmax**3)).bit_length()
    bs = {b for a,r in pool for b in divisors(r)}
    zs = list(shapes(f,bits,None))
    exceptional = [z for z in zs if 4*z[2] > z[1]**2]
    regular = [z for z in zs if 4*z[2] <= z[1]**2 and
               (36*c-196)*(z[1]**2-3*z[2]) <= 49*z[1]**2]
    count = 0
    out = []
    for Z,A,B,C,d,G in zs:
        if 4*B > A*A:
            ws = zs
        elif (36*c-196)*(A*A-3*B) <= 49*A*A:
            ws = regular+exceptional
        else:
            ws = exceptional
        if not ws:
            continue
        g = gcd(*G)
        for b in bs:
            if g%b:
                continue
            for W,R,S,T,e,J in ws:
                X = A+b*R
                P = A*A-3*B+b*b*(R*R-3*S)
                if X >= 2**bits or 36*c*P > 49*X*X:
                    continue
                h = gcd(*(x+b*y for x,y in zip(G,J)))
                if h <= X:
                    continue
                count += 1
                if b**3*T%C:
                    continue
                m = b**3*T//C
                candidates = [(a,r) for a,r in pool if r**3%m == 0 and r*r*(m+1) > X]
                for F in {v for a,r in candidates for v in divisors(r*r)}:
                    if F < 7 or X%((F-1)*d):
                        continue
                    L = X*F//(F-1)
                    if L%(b*e) or h%L or c*P > L*L:
                        continue
                    M = L//b
                    N,O = L**3//C,M**3//T
                    if N%(c*c) or O%(c*c) or N < 5*c*c or O < 4*c*c:
                        continue
                    if isqrt(F*N*O)**2 != F*N*O:
                        continue
                    alphas = [a for a,r in candidates if r*r%F == 0 and r*r*(m+1)%L == 0]
                    if not alphas:
                        continue
                    final = []
                    for a in alphas:
                        for _ in range(3):
                            a = f.sig(a)
                            y = f.mul(a,Z)
                            s = f.tr(y)
                            if c*f.variance(y) > L*L or (X-s)**3 < 27*b**3*T:
                                continue
                            if any(s > f.tr(f.mul(t,Z)) for t in (f.sig(a),f.sig(f.sig(a)))):
                                final.append(a)
                    out.append((Z,L,W,M,F,final))
    data = len(pool),rmax,bits,len(zs),count,len(out)
    print('Ratios, maximal r, bits, primitive elements, triples, spectra',c,data)
    for row in out:
        print('   Z,L,W,M,F,ratios',*row)
    assert data == {7:(282,624169,97,9485,55,4), 9:(14,477,45,1257,7,0)}[c]
    assert [row for row in out if row[-1]] == (
        [((1,3,2),28,(0,1,3),28,7,[(0,-1,1)])] if c == 7 else [])


if __name__ == '__main__':
    gap()
    for conductor in (7,9,13):
        field = Field(conductor)
        rational(field)
        four(field)
        if conductor != 13:
            large(field,190 if conductor == 7 else 19)

