"""Four fixed points. The negative pair with difference 2."""
from fractions import Fraction as Q
from functools import lru_cache
from math import isqrt, gcd
from collections import Counter

from integral import divisors
from ncmoving import units, pair

T,B,C=units(8)
M=[x*(t-2) for x,t in zip(C,T)]


@lru_cache(maxsize=4096)
def div(x):
    return tuple(divisors(x))


def gaps(n):
    for e in range(n):
        for q in range(1,128):
            if q*B[e]%B[n]:
                continue
            a=q*q*B[e]//B[n]
            d=a*(T[n-e]-2)
            if d>=127**2:
                break
            if a*a+1>=a*T[n-e]:
                continue
            assert (d*(T[e]-2))%B[e]==0
            x=isqrt(d*(T[e]-2)//B[e])
            assert x*x*B[e]==d*(T[e]-2)
            g=gcd(d//B[e],x,M[e])
            # Denominators for the first two dimension orbits.
            if 39*q*C[n]>2500*C[e]:
                continue
            yield e,q,d,g


def scales(n,e,q,d,g):
    lo=39*q*C[n]//10
    hi=250*C[e]-1
    for L in [1]+list(range(6,20,2)):
        if 4*L**3*d**4 < lo:
            continue
        for j in range(2,n):
            if (L*g*C[j]+C[e])<=q*C[n]:
                continue
            for r in div(g*L):
                if r*B[e]%B[j]:
                    continue
                p=C[e]+r*C[j]
                if 2*p>=hi or p<=q*C[n]:
                    continue
                h=r*r*B[e]//B[j]
                assert h>1
                a=4*L*d*d*(h-1)//B[e]
                b=g*L*(T[e]-T[j])
                bound=gcd(a,b,L*(M[e]+r*M[j]))
                if bound<lo:
                    continue
                if L==1:
                    assert bound<10**14
                    for k in div(bound):
                        if k>=lo and k<=hi and k>2*p and k%r==0:
                            yield k,j,r,()
                else:
                    k,u=divmod(2*L*p,L-4)
                    if u or k<lo or k>hi or k%r or k%L or bound%k:
                        continue
                    for i in [0,1]:
                        if (k//L)*B[e]%B[i]==0:
                            yield k,j,r,(i,L)


def raw():
    assert min(C[56:])>4*19**3*127**8
    for n in range(3,56):
        for e,q,d,g in gaps(n):
            if e<2: # Directly take all signed scales.
                for k in range(4,250*C[e],4):
                    if k%q or k<39*q*C[n]//10:
                        continue
                    for j in range(2,n):
                        for r in div(k):
                            if r*B[e]%B[j]:
                                continue
                            a=k//2-C[e]-r*C[j]
                            if a<=0:
                                continue
                            yield n,e,q,k,j,r,()
                            for i in range(j+1):
                                if a%C[i]==0 and k%(a//C[i])==0:
                                    L=k*C[i]//a
                                    if k%L==0 and (k//L)*B[e]%B[i]==0:
                                        yield n,e,q,k,j,r,(i,L)
                continue
            for k,j,r,I in scales(n,e,q,d,g):
                if k%q==0 and k%4==0:
                    yield n,e,q,k,j,r,I


def static(k,mass):
    a,b=mass.numerator,mass.denominator
    for f in div(k):
        if f>=4 and b<f*a<=2*b:
            g,h=divmod(f*b,f*a-b)
            if h==0 and k%g==0:
                yield (f,g)


def cost(i,r):
    return Q(T[i]-2,B[i]*r*r)


def signed(count):
    for n,e,q,k,j,r,I in raw():
        count[0]+=1
        l=k//q
        if k*k*B[e]%32:
            continue
        if not (pair(8,B[e],C[e],k) and pair(8,B[n],C[n],l)):
            continue
        if any(l%p for p in div(q) if p>1 and len(div(p))==2):
            continue
        w=[(e,k),(j,k//r)]+([I] if I else [])
        if any(h*h*B[a]%8 or (w.count((a,h))==1 and h*B[a]*C[a]%8) for a,h in w):
            continue
        count[1]+=1
        if sum(M[a]*(k//h) for a,h in w)%k:
            continue
        if sum(M[a]*T[a]*(k//h) for a,h in w)%k:
            continue
        count[2]+=1
        budget=Q(1,8)-2*cost(n,l)-sum(cost(a,h) for a,h in w)
        if budget<0:
            continue
        s=Q(C[n],l)
        t=Q(C[e],k)
        if 2*t>s:
            continue
        count[3]+=1
        residual=Q(1,2)-sum(Q(C[a],h) for a,h in w)
        if I:
            assert residual==0
            yield n,l,e,k,tuple(w[1:]),()
        elif residual>0:
            for f in static(k,residual):
                yield n,l,e,k,tuple(w[1:]),f


def square(x):
    return isqrt(x)**2==x


def costs(room,slots):
    """Each slot is a positive multiple of its stipulated reciprocal mass."""
    if not slots:
        if not room:
            yield ()
        return
    cost=slots[0]
    for x in range(1,1+room//cost):
        for rest in costs(room-x*cost,slots[1:]):
            yield (x,)+rest


def run():
    counts=Counter()
    records=[]
    for n,l,e,k,w,z in signed(counts):
        if len(z) and z[0]!=z[1] and not square(B[e]*B[w[0][0]]*z[0]*z[1]):
            continue
        opt=list(costs(Q(1,2)-Q(C[n],l),[Q(2,h) for i,h in w]+[Q(1,f) for f in z]))
        j,h=w[0]
        records.append((n,l,e,k,j,h,tuple(sorted(set(x[0] for x in opt)))))
    rows=sorted({tuple(r[:-1])+(x,) for r in records for x in r[-1]})
    assert len(records)==15 and len(rows)==6
    print("Difference two: signed records before the unit coefficient",len(records))
    print("  possible (n, l, e, k, j, h, x) by ordinary index")
    for i in sorted({r[0] for r in rows}):
        print(" ",[r for r in rows if r[0]==i])


if __name__=="__main__":
    run()
