"""Distinct integral supplementary codegrees in the signed sextic case."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product, combinations_with_replacement
from math import gcd, isqrt, lcm

fields = ((5,7), (5,9), (5,13), (5,19), (8,7), (8,9),
          (12,7), (12,9), (13,13), (21,7), (28,7), (56,7))


def upper(d,b):
    def root(x):
        return F(isqrt(10**16*x.numerator//x.denominator)+1,10**8)
    a = lcm(d,b)
    s = root(F(4,d))+F(1,5000)+(
        root(F(363,b))+root(F(363 if d%2 else 724,a)))/13
    return F(1+(1000*s)//1,1000)


@lru_cache(None)
def factors(n):
    e = {}
    for l in range(2,isqrt(n)+1):
        while n%l==0:
            e[l] = e.get(l,0)+1
            n //= l
    if n>1:
        e[n] = 1
    return e


def local(d,b,f,g):
    a,c = factors(f),factors(g)
    for l in a.keys()|c.keys():
        i,j = a.get(l,0),c.get(l,0)
        if d%l and (i+j)%2:
            return False
        if 1 in (i,j):
            if b%l or (i*j != int(d%l!=0)):
                return False
    return True


def indicators(j):
    if j%2:
        return [1]
    h = isqrt(min(8*j,j*j//6))//2
    return range(-2*h,2*h+1,2)


def scalar(d,b):
    M = upper(d,b)
    for f in range(7,20):
        for g in range(f+1,1600):
            if not local(d,b,f,g):
                continue
            t = 1-F(1,f)-F(1,g)
            if 3*t-1>=M:
                continue
            for u,v in product(indicators(f),indicators(g)):
                A,B = F(u,f),F(v,g)
                Q = 1-A-B
                if t+Q>=M or t+Q<F(5,4) or 2*t+Q<2 or Q<2*t-1:
                    continue
                if Q*Q+6*(A*A+B*B)>1 or Q*Q/t+u*A+v*B>8:
                    continue
                if not (f%2 or g%2) and (f+g-2*(u-v))%8:
                    continue
                yield f,g,u,v


def trace_test(f,g,columns):
    # Pairwise compatibility of residue classes for Tr E.
    classes = []
    for (j,m,h,k),(i,n,H,K) in combinations_with_replacement(columns,2):
        a,c,m0 = m*n,-f*h*H-g*k*K,i*j
        d = gcd(a,m0)
        if c%d:
            return False
        M = m0//d
        z = (c//d)*pow(a//d,-1,M)%M
        if any((z-u)%gcd(M,v) for u,v in classes):
            return False
        classes.append((z,M))
    return True


def columns(f,g,u,v):
    step = f//gcd(f,g)
    for r,l in product(range(-f,f+1,step),repeat=2):
        if (f%2 or g%2) and r!=l:
            continue
        x,y = g*r//f,g*l//f
        p,c = f-6-r,g-6-x
        q,z = f-6*u-l,g-6*v-y
        cols = ((f,1,p,r),(g,1,x,c),(f,u,q,l),(g,v,y,z))
        if any(j*j<6*m*m+h*h+k*k for j,m,h,k in cols):
            continue
        if not trace_test(f,g,cols):
            continue
        # Eight times each two-by-two form, scaled on both axes.
        for i,j in ((0,-1),(-2,1),(2,1)):
            h = 1+i+j
            A = 8*f*(f+i*p+j*q)-h*f*f
            B = 8*g*(i*r+j*l)-h*f*g
            C = 8*g*(g+i*c+j*z)-h*g*g
            if min(A,C,A*C-B*B)<0:
                break
        else:
            yield r,l


def run():
    for d,b in fields:
        L = list(scalar(d,b))
        R = Counter()
        for f,g,u,v in L:
            for r,l in columns(f,g,u,v):
                if d==5 and f==8:
                    assert b in (7,9) and u==2
                    if (r,l)==(2,0):
                        assert g>=32 and v==2
                    else:
                        assert (r,l) in ((1,0),(1,2)) and g>=72
                    R[f,r,l] += 1
                elif d==5:
                    assert b in (7,9) and (f,g,u,v) in ((9,16,1,2),(9,36,1,2))
                    assert b==7 or g==16
                    R[f,g] += 1
                else:
                    assert (d,b) in ((8,7),(8,9),(12,9)) and f==8 and u==2
                    assert (g,v) in ((9,1),(16,2),(32,2))
                    assert (d,b)==(8,7) or (g==9 or d==8 and g==16)
                    R[f,g] += 1
        print("Distinct signed",d,b,1000*upper(d,b),len(L),sorted(R.items()))


if __name__=='__main__':
    run()
