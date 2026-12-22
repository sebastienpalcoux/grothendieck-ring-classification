"""A nine and two eights in the rational quartic case."""
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import prod
from quarticrat import (FIFTEEN, high, ds, cyclic, prices, oddpart, ordp,
                        possible, lower)
from quarticfour import (split, indicators, H2, root, THREE, TWO, EPS, joint, R)


@cache
def star(p):
    # Conductor prime to three only. Use h = +/-3.
    def cost(i,l,m):
        return max(F(joint(*i,l,m,20),20*R), 2*root(F(1,i[0])))
    return [(F(l,20),F(m,20),sum(cost(i,l,m) for i in p)+EPS)
                   for l,m in THREE]


@cache
def single(p):
    A=[]
    for l,m in TWO:
        h=[root(H2(i,l,m)) for i in p]
        if prod(ds(p))%3:
            v=F(5,6)*sum(h)-(h[0] if cyclic(p)>1 else min(h))/3
        else:
            if cyclic(p)>1:continue
            v=sum(x*(F(1,2) if i[0]%3 else 1) for x,i in zip(h,p))
        A.append((l,m,v+EPS))
    return A


def weights(p,n,cap):
    s=lower(n)
    j=[t for t in n if t%3==0]
    for w in product(*(indicators(t,1) for t in n)):
        if not split(p) and w[0]!=w[1]:continue
        q=1-sum(F(i,t) for i,t in zip(w,n))
        if q<2*s-F(17,18) or q>1:continue
        lam=1+q-2*s
        if lam*(3-lam)<4*sum(F(i-2,t)**2 for i,t in zip(w,n)):continue
        r=max(s+(q-1)/2,5*s-2*q-2)
        if not prices(p,s,q,r,cap):continue
        if j==[9] and any(l*s+m*q>v for l,m,v in single(p)):continue
        if j in ([9],[9,9]) and prod(ds(p))%3:
            if any(l*s+m*q+s+F(len(j),9)>v+cap for l,m,v in star(p)):continue
        yield w,q


def run():
    a=b=c=0
    last=[]
    for p in high():
        if ds(p)==FIFTEEN:continue
        cap=F(16,33) if split(p) else F(2,5)
        for u in range(3):
            if u==1 and not split(p):continue
            s=F(23,36)-F(1,256)
            q=max(2*s-F(17,18),F(8,9)-F(u,4)-F(177,1000))
            r=s+(q-1)/2+(F(1,6) if u==2 else 0)
            a+=1
            assert not prices(p,s,q,r,cap)
        for h in range(9,256):
            n=(8,8,9,h)
            if h%4==2 or cyclic(p)%oddpart(h):continue
            if not possible(p,n):continue
            if ds(p)[1]!=ds(p)[2] and ordp(prod(n)*prod(ds(p)))%2:continue
            b+=1
            for w,q in weights(p,n,cap):
                s=lower(n)
                c+=1
                if w[:2]!=(2,2) or prices(p,s,q,s+(q-1)/2+F(1,6),cap):
                    last.append((ds(p),h,w))
    print("Two rational eights and a nine, endpoint tests",a,
          "finite field and length choices",b,"before last bound",c)
    remaining=((5,8,40),(5,12,60),(8,12,24),(12,17,204),
               (12,21,28),(12,33,44))
    assert (a,b,c)==(531,2250,16)
    assert sorted(last)==[(d,9,(2,2,1,1)) for d in remaining]
    print("  after the last bound",sorted(last))


if __name__=="__main__":run()
