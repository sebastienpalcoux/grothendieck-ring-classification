"""Four fixed points. The negative pair with difference 2."""
from itertools import product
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
        # Norm lower bounds on the positive evaluations of L.
        if 2*t>s:
            continue
        deficit=s-t
        for a,h in w[1:]:
            if a>=2:
                deficit-=(Q(C[a],h)-Q(2 if B[a]==1 else Q(1414,1000),h))
        if deficit>0:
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


def multiples(mass,slots,divs,low=5):
    if slots==0:
        if mass==0:
            yield ()
        return
    for x in divs:
        if x<low or x*mass>slots or x*mass<1:
            continue
        for tail in multiples(mass-Q(1,x),slots-1,divs,x):
            yield (x,)+tail


def ordinary(n,l,e,k,w,z):
    budget=(Q(1,8)-cost(e,k)-sum(cost(a,h) for a,h in w))/2-cost(n,l)
    mass=Q(1,2)-Q(C[n],l)
    odds=sorted(g for g in z if g%2)
    free=[]
    for i in range(1,n):
        for h in div(k):
            if k//h*B[e]%B[i] or h*h*B[i]%8 or cost(i,h)>budget or mass*h<=C[i]:
                continue
            free.append((i,h))
    # Two moving extra pairs would cost at least (.5-s)^2/4.
    if budget>=mass*mass/4:
        for i,h in free:
            for j,a in free:
                if (i,h)<=(j,a) and Q(C[i],h)+Q(C[j],a)==mass and cost(i,h)+cost(j,a)<=budget:
                    yield ((i,h),(j,a)),()
    for p in [()]+[(u,) for u in free]:
        if any(h*B[i]*C[i]%8 for i,h in p):
            continue
        if (M[n]*(k//l)+sum(M[i]*(k//h) for i,h in p))%k:
            continue
        if (M[n]*T[n]*(k//l)+sum(M[i]*T[i]*(k//h) for i,h in p))%k:
            continue
        residual=mass-sum(Q(C[i],h) for i,h in p)
        for f in multiples(residual,4-2*len(p),div(k)):
            if [x for x in f if x%2]!=odds:
                continue
            if len(f)==len(set(f)):
                weight=B[n]*(B[p[0][0]] if p else 1)*2**(1+len(p))
                for h in f:
                    weight*=h
                if not square(weight):
                    continue
            yield p,f


def outputs():
    counts=Counter()
    for row in sorted(signed(counts)):
        n,l,e,k,w,z=row
        if len(z) and z[0]!=z[1] and not square(B[e]*B[w[0][0]]*z[0]*z[1]):
            continue
        yield row,list(ordinary(*row))


def dimensions():
    # p=u+2m sqrt(2) and d_X=2(a+b sqrt(2)).
    # Sort fixed objects lexicographically by b, then a.
    for m in range(1,5):
        for b in product(range(6),repeat=4):
            if b!=tuple(sorted(b)) or 2*m*m+sum(x*x for x in b)!=35:
                continue
            for a in product(range(9),repeat=4):
                z=139-2*sum(x*x for x in a)
                if z<1 or not square(z):
                    continue
                u=isqrt(z)
                if u*m+sum(x*y for x,y in zip(a,b))!=49:
                    continue
                if any(x==y==0 for x,y in zip(a,b)):
                    continue
                if list(zip(b,a))==sorted(zip(b,a)):
                    yield u,m,a,b


def run():
    joint=set()
    spectra=set()
    for row,rr in outputs():
        n,l,e,k,w,z=row
        ms=Q(M[e],k)+sum(Q(M[i],h) for i,h in w)
        for p,f in rr:
            mo=Q(M[n],l)+sum(Q(M[i],h) for i,h in p)
            joint.add((n,l,e,k,mo,ms))
            if (mo-ms)%4==0:
                spectra.add((n,l,e,k,p,f))
    assert all(a[-1].denominator==a[-2].denominator==1 for a in joint)
    print("Difference two: indices, scales and positive squared lengths")
    print(sorted(tuple(map(int,a)) for a in joint))
    assert spectra=={(3,56,1,56,(),(8,8,28,28))}
    print("Congruent lengths:",sorted(spectra))
    dims=list(dimensions())
    print("Dimension vectors (u,m,a,b):",dims)
    assert dims==[(3,1,(2,3,4,6),(2,2,3,4)),(5,2,(1,2,4,6),(1,1,3,4))]
    for u,m,a,b in dims:
        rows=[]
        for r in product(range(-2,3),repeat=5):
            if sum(i*i for i in r)+r[0]**2!=6:
                continue
            if u*r[0]+sum(x*y for x,y in zip(a,r[1:]))!=-1:
                continue
            if 2*m*r[0]+sum(x*y for x,y in zip(b,r[1:]))==0:
                rows.append(r)
        print("Rational rows at eight for u =",u,rows)
        assert len(rows)==1


if __name__=="__main__":
    run()
