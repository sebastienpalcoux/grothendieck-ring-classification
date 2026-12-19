"""Positive dimension field Q(sqrt(2)), two unbounded rational codegrees."""
from fractions import Fraction as Q
from itertools import product
from math import isqrt
from highpu import coarse
from threefixed import single


def single_pair():
    for f in range(4,6):
        for g in range(max(5,f),8):
            for k in range(4,26,2):
                w = Q(2,k)
                s = 1-w-Q(1,f)-Q(1,g)
                if s*s+w*w/2 <= Q(1,8):
                    yield f,g,k,s,w


def moving():
    for f,g,k,s,w in single_pair():
        for a,b in product(single(f),single(g)):
            u,v = Q(a,f),Q(b,g)
            for y in range(-isqrt(8*k),isqrt(8*k)+1):
                for z in range(-isqrt(4*k),isqrt(4*k)+1):
                    if y%2 or (z-k//2)%2:
                        continue
                    t = Q(2*(y-z),k)
                    if k==6 and t!=w:
                        continue
                    d = 1-u-v-t
                    if d*d+t*t+2*(u*u+v*v)>1:
                        continue
                    if d*d/s+u*a+v*b+Q(2*y*y-4*y*z+4*z*z,k)>8:
                        continue
                    if all((2*s+r*d)**2+2*(w+r*Q(y-2*z,k))**2<=Q(1,2)
                           for r in (1,-1)):
                        yield f,g,k,a,b,y,z


def run():
    print("Silver positive with one fixed moving pair:",list(moving()))
    d = [(f,v) for c,f,v in coarse(1,(8,)) if 5 not in f]
    print("Silver positive without five:",sorted(set(f for f,v in d)))
    for f,v in d:
        if f==(4,6,7,10):
            assert v==(2,2,1,0)
        if f==(4,6,6,12) and v[1]==1:
            assert (v[0],v[3]) in ((0,8),(2,2))


if __name__=="__main__":
    run()
