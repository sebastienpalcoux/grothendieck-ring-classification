"""Static rows surviving the indicator and residue tests, two signed pairs at eight."""
from silvertwojoin import stat
from signedone import root
from math import isqrt
from fractions import Fraction as Q


def v2(k):return (k&-k).bit_length()-1


def price(f,g):
    y=Q(1,f)+Q(1,g)
    return max(v2(f),v2(g),1+v2(y.denominator))


def bounds(f,g):
    x=1-Q(1,f)-Q(1,g)
    assert x>=Q(3,4) or f==4
    K=price(f,g)
    lo=0 if g%2 or f%2 or K<3 else (Q(65,1000) if K>=5 else Q(6,100))
    P=Q(118,10**6)
    if f>4:
        P=Q(4,10**7)+Q(412,10**10)*(1/(x-Q(722,1000))+2/(x-Q(148,1000)))
        assert P<Q(22,10**7)
    for a,b,z,p,d,H in stat((f,g)):
        K=price(f,g)
        if f==4 and a>0 or a%2 and not f%2 or b%2 and not g%2 or z<=0:continue
        if f!=g and any((f%t==0 and f%(t*t) or g%t==0 and g%(t*t))and (a-b)%t for t in (3,5,11,13,19,29,37,43,53,59,61,67,83)):continue
        L=x+z
        if L>root(3*(Q(1,2)-2*lo))+2*P+2*root(p*P):continue
        if f==4:
            w=Q(5,1000)
            p1=Q(7,10**7)
            if L<=w+root(1-4*lo)+2*p1+root(p*(w+4*p1)):raise ValueError('w')
            U=p1+Q(412,10**10)/w
            if L>root(3*(Q(1,2)-2*lo))+2*U+2*root(p*U):continue
        if f==g and f%4==0 and f%8 and (a-b)%4:
            if L>root(Q(114,100))+2*P+2*root(p*P):continue
            K=3
        O=(Q(1,2)-(L-2*P-2*root(p*P))**2/3)/2
        yield a,b,K,O



def lengths():
    for f in range(4,36):
        for d in (1,2):
            m=f*d
            for j in range(isqrt(m),0,-1):
                if m%(j*j)==0:
                    m//=j*j;break
            for k in range(1,isqrt(65536//m)+1):
                g=m*k*k
                if g<f or f==6 and g%2 and g>=75:continue
                if f==g==4 or f==g==6 or f%2 and g%2:continue
                if f!=g and any((f%t==0 and f%(t*t) or g%t==0 and g%(t*t))and (f+g)%(t*t) for t in (3,5,11,13,19,29,37,43,53,59,61,67,83)):continue
                K=price(f,g)
                # Rough sum and Parseval tests before listing indicator entries.
                vmax=Q(1078,1000) if f%2==0 and g%2==0 and K>=3 else Q(1234,1000)
                if f==4:vmax=Q(1287,1000)
                u=0 if f==4 else (1 if f%2 else isqrt(min(8*f,f*f//2))//2*2)
                y=Q(2)-Q(1+u,f)-Q(1,g)-vmax
                if y>0 and y*y*g>8:continue
                yield f,g

def rows():
    for f,g in lengths():
        for a,b,K,O in bounds(f,g):
            yield f,g,a,b,K,O


def run():
    L=sorted(set(rows()))
    assert all(f>=5 for f,g,a,b,K,O in L)
    odd=[r for r in L if r[0]%2 or r[1]%2]
    low=[r for r in L if not r[0]%2 and not r[1]%2 and r[4]<3]
    high=[r for r in L if not r[0]%2 and not r[1]%2 and r[4]>=3]
    print("Eight, odd signed lengths", [r[:4] for r in odd])
    for f,g,a,b,K,O in odd:
        lim={(7,14):601,(7,28):192,(8,9):309,(9,16):529,(9,18):243}
        assert O<Q(lim[f,g],10000)
    A=[r for r in low if r[0]%4]
    B=[r for r in low if not r[0]%4]
    assert all(g%4==2 and O<Q(86,1000) for f,g,a,b,K,O in A)
    assert all(f==g and O<Q(5,100) for f,g,a,b,K,O in B)
    print("  low valuation", len(A), len(B),sorted(set((f,g) for f,g,a,b,K,O in B)))
    print("  remaining",len(high), [r[:4] for r in high])
    assert all(f>=6 and g<=300 and O<Q(124,1000) for f,g,a,b,K,O in high)


if __name__=='__main__':
    run()