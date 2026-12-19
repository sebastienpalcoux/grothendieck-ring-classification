"""Bounding one auxiliary multiplier at eight. The length may be repeated."""
from collections import defaultdict
from bisect import bisect_left,bisect_right
from functools import lru_cache
from math import gcd,isqrt,lcm

from silvertwodirect import static,final
from silverdata import B,C,M,T,f
from signedhigh import trace_gcd
from signedone import divs,scales
cap0=5000
def parameters(F=1):
    assert C[-2] > 4*(cap0*F)**3*2010**8
    for delta in range(1,len(T)):
        if T[delta]>2010**2+2:break
        for par in (0,1):
            be,bn=B[par],B[(par+delta)%2]
            step=bn//gcd(bn,be)
            for q in range(step,isqrt(2010*bn//be)+1,step):
                a=q*q*be//bn
                d=a*(T[delta]-2)
                if a*a+1>=a*T[delta] or d>=2010**2:break
                for e in range(6-par,len(T)-delta,2):
                    n=e+delta
                    U=q*C[n]
                    if 2000*C[e]*501<=1000*U or 4*(F*cap0)**3*d**4<U:break
                    gs=trace_gcd(d,T[e],be,C[e])
                    if 4*(F*cap0)**3*d*d*gs*gs>=U:yield n,e,q,d,gs


def bounds():
    L={}
    for i in range(1,len(T)):
        a=(100*C[i]+72)//73
        if a>cap0:break
        L[i]=a,min(5000*C[i],cap0)
    return L


@lru_cache(None)
def limited(e,i,cap):
    a=T[e]-T[i]
    return [h for h in range(1,cap+1) if a%h==0 and lcm(h,f.H0[i])<=cap]


@lru_cache(250)
def factors(e,i,s,cap):
    # h=l/gcd(l,s) divides T_e-T_i and b.
    return sorted(p*h for p in divs(s) for h in limited(e,i,cap) if gcd(h,s//p)==1)


def trials():
    # The case of rational static evaluations.
    L=bounds()
    assert max(b for a,b in L.values())<=5000
    for n,e,q,d,s in parameters():
        O=16*q*q*(T[n]-2)//B[n]+8*(T[e]-2)//B[e]
        low=max(100001,(1000*q*C[n]+500)//501,isqrt((O-1)//4)+1)
        high=2000*C[e]-1
        if low>high:
            continue
        step=lcm(q*f.Hn[n],f.Hn[e])
        be=B[e]
        for i,(a,b) in L.items():
            if i>=n or s*b*max(C[n-1],C[n-2])*5000<low:
                continue
            H=factors(e,i,s,b)
            if not H:
                continue
            R=(low+b-1)//b
            first=(low+4999)//5000
            last=(high*73)//100
            basis=B[i]//gcd(be,B[i])
            for j in range(1,n):
                if i==j==1:
                    continue
                ma=min(H[-1],last//C[j])
                mi=max(1,(first+C[j]-1)//C[j])
                if mi>ma:
                    continue
                bj=B[j]
                G=abs(s*(T[e]-T[j]))
                if G and (G<R or G%basis):
                    continue
                lo=bisect_left(H,mi)
                hi=bisect_right(H,ma)
                for l in H[lo:hi]:
                    if l*be%bj:
                        continue
                    m=l*l*be//bj
                    if m==1:
                        continue
                    F=gcd(G,4*d*d*(m-1)//be)
                    if F<R:
                        continue
                    W=M[e]+l*M[j]
                    F=gcd(F,W)
                    if F<R or F%basis:
                        continue
                    U=lcm(step,l*f.H0[j])
                    z=lcm(l//gcd(l,s),f.H0[i])
                    if U//gcd(F,U)>b or z>b:
                        continue
                    minK=max(low,(100*l*C[j]+72)//73)
                    maxK=min(high,l*C[j]*5000)
                    if F*b<minK or maxK<minK:
                        continue
                    for r in scales(F,basis,(minK+b-1)//b,maxK//a):
                        if (M[e]+r*M[i])%l:
                            continue
                        A=C[e]+l*C[j]+r*C[i]
                        st=lcm(U//gcd(U,r),z)
                        lowb=max(a,(minK+r-1)//r,(A+r-1)//r)
                        highb=min(b,maxK//r,2*A//r)
                        if highb<lowb or st>highb:
                            continue
                        K=gcd(W//r+M[i],M[i]*(T[i]-T[j])*(T[i]-T[e]))
                        if K<lowb or K%st:
                            continue
                        for b0 in scales(K,st,lowb,highb):
                            k=b0*r
                            if pow(B[n]*(k//q),k.bit_length(),k):
                                continue
                            for g,u in static(k,k-A):
                                if not final(n,e,q,k,i,b0,j,l,g,u):
                                    continue
                                yield ((e,k),(i,b0),(j,k//l)),n,q,(g,u)






def inputrows():
    D=defaultdict(list)
    for n,e,q,d,s in parameters(124):
        O=16*q*q*(T[n]-2)//B[n]+8*(T[e]-2)//B[e]
        low=max(100001,(1000*q*C[n]+500)//501,isqrt((O-1)//4)+1)
        if low<2000*C[e]:
            D[e].append((n,q,d,s,low))
    return D

def exceptional():
    # Equal static lengths over Q(sqrt(2)).
    V=inputrows()
    for e,L in sorted(V.items()):
        vmax=max(n for n,q,d,s,m in L)
        low=min(m for n,q,d,s,m in L)
        high=2000*C[e]-1
        be=B[e]
        U=lcm(*(gcd(2*s,C[e]) for n,q,d,s,m in L))
        Z=4*lcm(*(d for n,q,d,s,m in L))**2//be
        for i,(a,b0) in bounds().items():
            if i>=vmax:continue
            b=min(b0,38*C[i])
            mi=(low+b-1)//b
            ma=high//a
            for j in range(1,vmax):
                if i==j==1:continue
                bj=B[j]
                d1=T[e]-T[j]
                B0=C[j]
                aj=low//(38*B0)+1
                bj0=high*73//(100*B0)
                fc=2*(T[e]-2)*(T[i]-2)*(T[j]-2)
                for g in range(8,128,4):
                    if fc%g:continue
                    if i!=j and (e+i+j)%2:continue
                    # I is the smaller multiplier of the two supplementary pairs.
                    x=g-2
                    w=g//2
                    m=w*U
                    if m*b<aj or (d1 and m*abs(d1)<mi):continue
                    D=factors(e,i,m,b)
                    for l in D[bisect_left(D,aj):bisect_right(D,min(bj0,ma))]:
                        if l*be%bj:continue
                        m1=l*l*be//bj
                        if m1==1:continue
                        A=C[e]+l*B0
                        W=M[e]+l*M[j]
                        P=gcd(A*w,W)
                        if P<mi or P<l:continue
                        F=gcd(P,m*d1,g*Z*(m1-1))
                        if F<mi or F<l:continue
                        low0=max(low,(100*l*B0+72)//73)
                        hi0=min(high,38*l*B0)
                        if hi0<low0:continue
                        for r in scales(F,1,max(l,(low0+b-1)//b),hi0//a):
                            if (M[e]+r*M[i])%l:continue
                            k,rem=divmod(g*(A+r*C[i]),g-2)
                            if rem or not low0<=k<=hi0 or k%l or k%r or k%g:continue
                            h=k//r
                            if h>b or h%f.H0[i] or (k//l)%f.H0[j] or k%f.Hn[e]:continue
                            for n,q,d,s,lo in L:
                                if lo>k or n<=max(i,j) or k%(q*f.Hn[n]) or pow(B[n]*(k//q),k.bit_length(),k):
                                    continue
                                if final(n,e,q,k,i,h,j,l,g,g):
                                    yield ((e,k),(i,h),(j,k//l)),n,q,(g,g)


def run():
    from silvertwojoin import ready,quick
    for fn in (trials,exceptional):
        A=sorted(set(fn()))
        L=[p for p in A if (p[-1][0]!=p[-1][1] or p[-1][0]<128) and ready(p,None)]
        W=[(p,y)for p in L for y in f.ordinary(*p)]
        print("Eight, smaller multiplier <= 5000",fn.__name__,len(A),len(L),len(W))
        assert not any(quick(p,y)for p,y in W)
    factors.cache_clear()
    limited.cache_clear()


if __name__=="__main__":
    run()
