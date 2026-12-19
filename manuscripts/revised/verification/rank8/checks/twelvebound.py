"""Limiting masses at quadratic discriminant twelve."""
from highpu import coarse, fields, B
from math import isqrt,prod


def lists():
    for c,f,b in coarse(2,(12,)):
        if 5 in f or f==(6,)*4:continue
        for w in fields(f):
            n=prod(f)*prod(abs(d) for h,d in w)
            for m in (1,B(c)):
                if isqrt(n*m)**2==n*m:
                    if f==(4,6,6,100):assert b[1]!=1
                    if f==(4,6,8,18):assert b[1]==b[3]==0
                    if f==(4,6,8,8):
                        assert (b[0],b[1],2*b[2]) in ((0,0,8),(0,2,6),(0,4,2),(2,0,4),(2,2,2))
                    if f==(4,8,8,8):assert 3*b[1]==8-2*b[0]
                    yield f,w,m


def run():
    print("Spherical twelve, one moving pair:")
    d=sorted(set(f for c,f,b in coarse(1,(12,))))
    print(d)
    assert all(b[0]==2 and b[1]==1 for c,f,b in coarse(1,(12,)) if f==(4,6,6,7))
    assert all(b[0]==2 for c,f,b in coarse(2,(12,)) if f==(4,5,9,20))
    print("Spherical twelve, two moving pairs:")
    print(sorted(set(lists())))


if __name__=="__main__":
    run()
