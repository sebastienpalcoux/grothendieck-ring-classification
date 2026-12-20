"""Three rational eights and one longer row."""
from collections import defaultdict
from fractions import Fraction as F
from math import prod, isqrt
from quarticrat import (FIFTEEN, high, ds, cyclic, prices, oddpart, ordp,
                        possible, weights, lower, upper)
from quarticfour import split, same
from quarticprime import min_norm


def tail():
    out=[]
    for p in high():
        cap=F(16,33) if split(p) else F(2,5)
        for j in range(4):
            if j in (1,2) and not split(p):continue
            s=F(5,8)-F(1,648)
            q=max(2*s-1,1-F(j,4)-F(1,9))
            r=s+(q-1)/2+(F(3,10) if j==3 else 0)
            if prices(p,s,q,r,cap):
                out.append((ds(p),j))
                if ds(p)==(8,16,16):
                    assert not prices(p,s,q,s,cap)
                    assert not prices(p,s,q,s+(q-1)/2+F(3,8),cap)
    return out


def short():
    out=defaultdict(list)
    for p in high():
        cap=F(16,33) if split(p) else F(2,5)
        for h in range(9,648):
            n=(8,8,8,h)
            s=lower(n)
            if s>upper(p,cap):break
            if cyclic(p)%oddpart(h) or not possible(p,n):continue
            if ds(p)[1]!=ds(p)[2] and ordp(prod(n)*prod(ds(p)))%2:continue
            for w in weights(p,n,cap):
                if not w[0]<=w[1]<=w[2]:continue
                if not split(p):
                    if w[0]!=w[2]:continue
                    if h%2==0 and not same(n,w,(0,3)):continue
                if w[:3]==(2,2,2):
                    c=w[3]
                    if c==2 and h&(h-1):continue
                    a=F(3,10)
                    if not split(p) and ordp(h)!=3:
                        a=F(3,8)
                        if c<0:continue
                    q=F(1,4)-F(c,h)
                    if not prices(p,s,q,s+(q-1)/2+a,cap):continue
                out[ds(p)].append((h,w))
    return out


def extend(rows,h,c):
    equal=[i for i in range(1,7) if all(v[i-1]==v[i] for v in rows)]
    r=[0]*7
    left=[tuple(sum(x*x for x in v[i:]) for v in rows) for i in range(8)]

    def fill(i,m,t,b):
        if (7-i)*m<t*t or (m-t)%2:return
        if any(x*x>m*y for x,y in zip(b,left[i])):return
        if i==7:
            if not m:yield rows+(tuple(r),)
            return
        q=isqrt(m)
        start=max(-q,r[i-1]) if i in equal else -q
        step=2 if rows and h%2==0 else 1
        if step==2:start+=(rows[0][i]-start)%2
        for x in range(start,q+1,step):
            r[i]=x
            yield from fill(i+1,m-x*x,t-x,tuple(z-x*v[i] for z,v in zip(b,rows)))
    yield from fill(0,h-1,c-1,(-1,)*len(rows))


def frames():
    A=[()]
    for size in (3,4,6):
        A=[b for a in A for b in extend(a,8,2)]
        assert len(A)==size
    for h in (9,16,25,32,36,49,64,81):
        c=1 if h%2 else 0 if h==36 else 2
        B=[b for a in A for b in extend(a,h,c)]
        v=min((min_norm(list(zip(*b))) for b in B),default=None)
        print("  h, arrays, least one-norm",h,len(B),str(v))
        if h in (16,32,64):assert not B
        else:assert v>=(F(21,2) if h==9 else 9)


def run():
    a=tail()
    print("Three rational eights, h >= 648",a)
    assert set(a)=={(FIFTEEN,3),((8,16,16),3)}
    b=short()
    assert all(w[:3]==(2,2,2) for t in b.values() for h,w in t)
    for f,t in sorted(b.items()):
        print("  fields and (h, evaluation)",f,[(h,w[-1]) for h,w in t])
    assert len(b)==5 and sum(map(len,b.values()))==15
    frames()


if __name__=="__main__":run()
