"""Five ordinary rational codegrees in cubic descent."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product,combinations_with_replacement
from math import lcm,gcd

from cubiccolumns import congruent,power,rows,tabs,v2
from cubicmixed import (add_triple,blocksum,gram,pairs,params,ptest,
                        scalar_test,tritem,uvalues)


@lru_cache(None)
def tails(odd):
    out=[]
    for v in combinations_with_replacement(range(4,144,4),4-len(odd)):
        if v[1]==4:continue
        F=odd+v
        s=1-sum(Q(1,i) for i in F)-Q(1,v[-1])
        L=s*s+3*sum(Q(1,i*i) for i in F)
        if 3*L+Q(6111,4000)*s*s<=Q(18732,10000):
            out.append((F,s,L))
    return out


def blocks(F,B):
    # Perron triple, then the four shown entries and the last one.
    if B[1]:
        for j,t in product(range(5),range(2)):
            yield (t,)+tuple(t if i==j else 1-t for i in range(5))
    else:
        yield (0,)+tuple(v%2 for v in F)+(0,)


def partial(row,B,e,d,C,V,rec,F,area,I):
    f,g=row[:2]
    if max(map(v2,F))>e:return
    if 4 in F and I[1+F.index(4)]!=I[0]:return
    inds=list(zip(F,I[1:]))
    # Mass of the block of E in the split case.
    s0=1-sum(Q(1,x) for x in F)
    if B[1]:
        t0=s0*(1-I[0])+sum(Q(1,x) for x,j in inds if not j)-Q(1,row[B[2]])
        t1=t0+Q(I[0]-I[-1],F[-1])
        (l,h),_=area
        if h<min(t0,t1) or l>max(t0,t1):return
    if not congruent(row,e,d,rec):return
    opts=[]
    for h,i in inds:
        w=[]
        for col in pairs(row,h,e,d,i,B,C):
            t=tritem(row,h,col)
            if congruent(row,e,d,rec+(t,)):w.append((col[:2],t))
        if not w:return
        opts.append(w)
    for dd in ([e] if 4 in F else range(2,e+1)):
        H=(sum(v2(h)==e for h in F)+(dd==e))%2
        for x,y in product(*(uvalues(row,j,e,dd,I[0],B) for j in range(2))):
            if Q(x,f)+Q(y,g)+s0-Q(1,F[-1])>=1:continue
            if not ptest(row,C,V,gram(((x,y),),(3,))):continue
            for p in product(*opts):
                if any(F[j]==F[j+1] and I[j+1]==I[j+2] and p[j][0]>p[j+1][0]
                       for j in range(3)):continue
                cols=tuple(i[0] for i in p)
                nn=f-3*x-sum(u for u,v in cols),g-3*y-sum(v for u,v in cols)
                if any((not B[2+j] or power(r)) and nn[j]%2!=H
                       for j,r in enumerate(row[:2])):continue
                X=((x,y),)+cols+(nn,)
                weights=(3,1,1,1,1,1)
                if not blocksum(X,weights,I,C,B):continue
                G=gram(X,weights)
                if not ptest(row,C,V,G):continue
                if not congruent(row,e,d,rec+tuple(i[1] for i in p)):continue
                yield dd,X,G


def last_local(F,X,e,d,dd,I,row,B,h):
    z=v2(h)
    if z>e:return False
    s0=max(max(map(v2,F)),z)
    if s0<dd:return False
    n=1<<(s0-dd+1)
    mass=sum((1<<(s0-v2(f)))*pow(f>>v2(f),-1,n) for f in F+(h,))
    if mass%n!=n//2:return False
    f,g=row[:2]
    a,b=X[-1]
    if a*h%f or b*h%g:return False
    l,u=a*h//f,b*h//g
    if I[-1]==0 and (l%2!=(v2(f)==e) or u%2!=(v2(g)==e)):return False
    y=h-l-u-3
    if (y<<d)%(1<<z):return False
    if I[-1]==0 and y%2!=(e==d):return False
    if B[1]==0 and ((y<<d)>>z)%2!=(e==z):return False
    return True


def remaining(row,B,e,d,C,V,F,area,I,dd,X,G,cap):
    f,g=row[:2]
    u,v=X[-1]
    step=lcm(f//gcd(u,f),g//gcd(v,g),4)
    if (step-u*step//f-v*step//g)%3:step*=3
    def feasible(h):
        return cap and v2(h)>=e-1 or last_local(F,X,e,d,dd,I,row,B,h)
    b0=1-sum(Q(1,x) for x in F)
    def test(a0,a1):
        # Last reciprocal in [a0,a1].
        s=b0-a1
        if s+Q(X[0][0],f)+Q(X[0][1],g)>=1:return False
        h=(b0-a0,)+tuple(Q(1,i) for i in F)+(a0,)
        dh=(a0-a1,0,0,0,0,a1-a0)
        L=s*s+3*sum(i*i for i in h[1:])
        R1=scalar_test(row,area,L,s*s/4)
        if not R1:return False
        return add_triple(row,R1,L,C,V,X,G,h,dh)
    def work(l,r):
        if l==r and not feasible(l*step):return
        if not test(Q(1,r*step),Q(1,l*step)):return
        if l==r:yield l*step
        else:
            mid=(l+r)//2
            yield from work(l,mid)
            yield from work(mid+1,r)
    j=(F[-1]+step-1)//step
    for z in range(7):
        if not test(0,Q(1,j*step)):return
        yield from work(j,2*j-1)
        j*=2
    # Zero marks an unresolved infinite interval.
    if test(0,Q(1,j*step)):yield 0


def run():
    count=Counter()
    out=set()
    for row in rows():
        odd=tuple(r for r in row[:2] if r%2)
        for B,e,d,C,V,rec,R in tabs(row):
            for F,s,L in tails(odd):
                area=scalar_test(row,R,L,s*s/4)
                if not area:continue
                count['areas']+=1
                old=2*max(map(v2,row[:2]))
                new=max(old,2*max(map(v2,F)))
                for (i,j),I in product(params(e,d,old,new),blocks(F,B)):
                    for dd,X,G in partial(row,B,i,j,C,V,rec,F,area,I):
                        count['partial']+=1
                        for n in remaining(row,B,i,j,C,V,F,area,I,dd,X,G,i==new):
                            assert n>0 and not B[1]
                            if row[0]==8:
                                assert i==j==3 and i<new
                            out.add((row,F+(n,),dd))
                            count['last']+=1
    print("Rational ordinary boxes",sorted(count.items()))
    print("Rational ordinary possibilities",len(out),sorted(out))


if __name__=='__main__':
    if not __debug__:
        raise SystemExit("Enable assertions")
    run()
