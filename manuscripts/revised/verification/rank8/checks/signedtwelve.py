"""Signed static rows with three unbounded moving pairs at disc. 12."""
from fractions import Fraction as Q
from itertools import product
from math import isqrt


def square(n):
    return isqrt(n)**2 == n


def values(f, repeated):
    if f%2:
        return [1]
    limit = isqrt(f*f//2)
    if repeated:
        return range(-limit,limit+1)
    return range(-2*(limit//2),limit+1,2)


def pairs():
    for f in range(4,12):
        for g in range(f,151):
            x = 1-Q(1,f)-Q(1,g)
            if x >= Q(824,1000):
                continue
            if f != g and not (square(2*f*g) or square(3*f*g)):
                continue
            for a,b in product(values(f,f==g),values(g,f==g)):
                if f==g and a!=b and (a%2 or b%2 or a>b):
                    continue
                u,v = Q(a,f),Q(b,g)
                if not x < u+v < 1:
                    continue
                if 2*(u*u+v*v)+(1-u-v)**2/3 > 1:
                    continue
                if a*u+b*v+(1-u-v)**2/x > 8:
                    continue
                yield f,g,a,b


def run():
    groups = {}
    for f,g,a,b in pairs():
        groups.setdefault((f,g),[]).append((a,b))
        assert f<g and f in (4,5,6,8)
        if f==4:
            assert a==2 and (g%8!=4 or (g,b)==(12,4))
        elif f==5:
            assert g==10
        else:
            L = 2-Q(1+a,f)-Q(1+b,g)
            assert a>1 and b>1 and L>=Q(7,8)
            if f==8:
                assert g==16 and L==Q(15,16)
    print("Signed statics at twelve:",len(groups),"lists,",
          sum(map(len,groups.values())),"values")
    for pair,options in groups.items():
        print(pair,options)


if __name__ == "__main__":
    run()
