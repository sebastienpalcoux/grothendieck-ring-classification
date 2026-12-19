"""A formal codegree three in a spherical quadratic realization."""
from fractions import Fraction as Q
from itertools import combinations_with_replacement
from math import isqrt


def split_lists():
    for h in (12,21,30):
        divisors = [i for i in range(4,2*h+1) if (2*h)%i == 0 and i%3]
        for moving in (0,1):
            for fs in combinations_with_replacement(divisors,4-2*moving):
                w = Q(2,3) - Q(2,h) - sum(Q(1,i) for i in fs)
                if w < 0 or (w > 0) != bool(moving) or (h*w).denominator != 1:
                    continue
                cost = Q(9,h*h) + 6*(w*w/2 + sum(Q(1,i*i) for i in fs))
                if 2*cost <= 1+Q(3,h):
                    yield h,fs,w


def moving():
    for i in range(-10,11,2):
        for j in range(-12,13,2):
            d = Q(i,12)
            e = Q(2,3)-2*d-Q(j,8)
            R = 8-Q(1,3)-Q(i*i,12)-Q(j*j,16)-12*d*d
            if R < 0:
                continue
            err = Q(isqrt(int(4*R*10**12/5192))+1,10**6)
            for a, cap in [(0,1),(2,4),(4,9)]:
                x = max(0,abs(d+Q(a,12))-Q(1,500))
                y = max(0,abs(e+Q(a,4))-err-Q(a,2596))
                if 13*(x*x+y*y) > cap:
                    break
            else:
                yield i,j


def directions():
    for t in combinations_with_replacement(range(1,7),7):
        if sum(i*i for i in t) != 48:
            continue
        for x in sorted(set(t)):
            if t.count(x) < 2:
                continue
            remaining = list(t)
            remaining.remove(x)
            remaining.remove(x)
            v = (x,x)+tuple(remaining)

            def rec(a, budget, dot):
                i = len(a)
                if i == 7:
                    if budget or dot:
                        return
                    lam = (1,-1,0,0,0,0,0)
                    if any(all((z+s*y+b)%3 == 0 for z,y,b in zip(a,v,lam))
                           for s in (1,-1)):
                        yield v,a
                    return
                for z in range(-isqrt(budget), isqrt(budget)+1):
                    if (z-v[i])%2 or i == 1 and z != a[0]+2:
                        continue
                    if i > 2 and v[i]==v[i-1] and z < a[i-1]:
                        continue
                    k = dot+z*v[i]
                    if k*k <= (budget-z*z)*sum(b*b for b in v[i+1:]):
                        yield from rec(a+(z,),budget-z*z,k)
            yield from rec((),44,0)


def heights(a,v):
    assert a
    c = (a*a-v*v)//4
    m = 12*(a*a+v*v)
    for b in range(1,m+1):
        if m*m%b:
            continue
        for u in {b,-b,m*m//b,-(m*m//b)}:
            if (u-c)%(6*a*v):
                continue
            j = (u-c)//(6*a*v)
            if j < 1:
                continue
            if (576*(1+144*j*j))%u == (24*a*(1+144*j*j))%u == 0:
                yield j


def run():
    lists = list(split_lists())
    assert lists == [(12,(8,)*4,0),(12,(8,8),Q(1,4)),
                     (21,(7,)*4,0),(21,(7,7),Q(2,7))]
    print("Split three, static tails and supplementary mass:", lists)
    assert not list(moving())
    data = list(directions())
    assert len(data) == 14
    for v,a in data:
        assert not set.intersection(*(set(heights(x,y))
                                      for x,y in zip(a,v) if x))
    print("Split three: no indicator pair, 14 directions, no heights")


if __name__ == "__main__":
    run()
