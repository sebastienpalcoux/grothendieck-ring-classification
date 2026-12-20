"""A nine and two eights in the rational quartic case."""
from fractions import Fraction as F
from math import prod
from quarticrat import (FIFTEEN, high, ds, cyclic, prices, oddpart, ordp,
                        possible, weights, lower)
from quarticfour import split


def run():
    a=b=c=0
    for p in high():
        if ds(p)==FIFTEEN:continue
        cap=F(16,33) if split(p) else F(2,5)
        for u in range(3):
            if u==1 and not split(p):continue
            s=F(23,36)-F(1,100)
            q=max(2*s-F(17,18),F(8,9)-F(u,4)-F(283,1000))
            r=s+(q-1)/2+(F(5,24) if u==2 else 0)
            a+=1
            assert not prices(p,s,q,r,cap)
        for h in range(9,100):
            n=(8,8,9,h)
            if h%4==2 or cyclic(p)%oddpart(h):continue
            if not possible(p,n):continue
            if ds(p)[1]!=ds(p)[2] and ordp(prod(n)*prod(ds(p)))%2:continue
            b+=1
            for w in weights(p,n,cap):
                if not split(p) and w[0]!=w[1]:continue
                s=lower(n)
                q=1-sum(F(i,t) for i,t in zip(w,n))
                if q<2*s-F(17,18):continue
                c+=1
                assert w[:2]==(2,2) and not prices(p,s,q,s+(q-1)/2+F(5,24),cap)
    print("Two rational eights and a nine, endpoint tests",a,
          "finite field and length choices",b,"before last bound",c)


if __name__=="__main__":run()
