"""Four fixed points. The two static negative characters, cubic field."""
from math import isqrt, prod, gcd
from fractions import Fraction as Q
from integral import divisors, factors
from oddcubic import conductors, norms


def bounded():
    for c in conductors(63):
        U = 10**7 if c == 7 else 10000
        for C in norms(c):
            step = 4*prod(p**((v+2)//3) for p,v in factors(c*c*C))
            rad = prod(p for p,v in factors(C))
            L = 0
            while True:
                L += step
                if L**3 >= 12*U*U*C:
                    break
                for h in divisors(L//2):
                    H = L//h
                    if H <= 4:
                        continue
                    A = L//4+h
                    if A % rad or A%2 == 0 or A**3 <= 27*C:
                        continue
                    # B=C*b.  Solve A^2 b = 9A (mod L).
                    g = gcd(A*A,L)
                    if 9*A % g:
                        continue
                    M = L//g
                    b0 = ((9*A//g)*pow(A*A//g,-1,M))%M
                    for b in range(b0,3*U//L+1,M):
                        if b*b*C <= 3*A or (b*b*C-3*A)%L:
                            continue
                        B = C*b
                        if 3*B >= A*A or c*(A*A-3*B)>L*L:
                            continue
                        d = B*B*(A*A-4*B)+(18*A*B-4*A**3-27*C)*C
                        if d <= 0 or isqrt(d)**2 != d or isqrt(d)%c:
                            continue
                        yield (c,H,L,A,B,C,isqrt(d))


def v2(n):
    return (n & -n).bit_length()-1


def triples(H,L=None):
    if not L:
        L = 12*H
    e = v2(H)+2-v2(H+4)
    if e < 2 or e < v2(H):
        return
    w = Q(1,4)-Q(1,H)
    # If 4 divides H then H*j_i/4 is integral. Otherwise
    # exactly one j_i is odd and the other two are zero.
    for a in range(5,int(3/w)+1):
        if L%a:
            continue
        v = w-Q(1,a)
        if v <= 0:
            continue
        for b in range(a,int(2/v)+1):
            if L%b:
                continue
            z = v-Q(1,b)
            if z <= 0 or z.numerator != 1 or z.denominator < b:
                continue
            c = z.denominator
            F = (a,b,c)
            if L%c or any(12*H%f for f in F):
                continue
            if max(map(v2,F)) != e:
                continue
            if sum(3*H%f != 0 for f in F) != (H%4 != 0):
                continue
            yield F


def vals(f):
    if f%2:
        return [1]
    return range(-2*(isqrt(3*f)//2),isqrt(3*f)+1,2)


def moments(H,F,bound):
    a,b,c = F
    s = Q(1,4)+Q(1,H)
    for x in vals(a):
        u = Q(x*x,a)
        if u>3:
            continue
        for y in vals(b):
            if a == b and x>y:
                continue
            v = u+Q(y*y,b)
            if v>3:
                continue
            for z in vals(c):
                if b == c and y>z:
                    continue
                V = (x,y,z)
                r = Q(x,a)+Q(y,b)+Q(z,c)
                if r<=0 or (H*r).denominator != 1:
                    continue
                k = v+Q(z*z,c)+H*r*r
                if k not in (1,3):
                    continue
                h = 1+2*s-r
                if h>bound:
                    continue
                g = 1+h-4*s
                low = Q(3,2)+3*(r+Q(2,H))**2
                low += 3*sum(Q((x-2)**2,f*f) for f,x in zip(F,V))
                if g*(3-g) >= low:
                    yield V,r,k,h


def run():
    out = set()
    for H in range(6,85,2):
        for F in triples(H):
            for V,r,k,h in moments(H,F,Q(164,125)):
                out.add((H,F))
    print("Cubic, large dimension",sorted(out))
    assert sorted({H for H,F in out}) == [30,40,42]
    assert [F for H,F in out if H==42] == [(7,14,84)]
    rows = sorted(bounded())
    print("Cubic, bounded dimension", rows)
    assert len(rows)==4
    for c,H,L,A,B,C,d in rows:
        sets = sorted(triples(H,L))
        print("L, H, triples", L,H,sets)
        if H==56:
            assert all(len(set(F))==3 and 14 in F for F in sets)
            continue
        assert H in (8,16)
        bound = Q(2)
        if H == 16:
            assert 3*90000*C < L*B and c == 7
            bound = Q(67,50)
        assert not any(list(moments(H,F,bound)) for F in sets)


if __name__ == "__main__":
    run()
