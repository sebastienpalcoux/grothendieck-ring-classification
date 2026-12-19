"""Two supplementary signed pairs at twelve, one bounded by two million."""
from bisect import bisect_left,bisect_right
from fractions import Fraction as Q
from functools import lru_cache
from math import gcd,isqrt,lcm

from signed12direct import static
from signed12four import B,C,M,T,f
from signed12tiny import moving
from signed12middle import label,final
from signedhigh import trace_gcd
from signedone import divs,scales


def parameters():
    # e >= 6, 1/2000 < t, s < .43, d < 2000^2, b <= 10000.
    assert C[-2]>4*10000**3*2000**8
    for delta in range(1,len(T)):
        if T[delta]>2000**2+2:
            break
        for par in (0,1):
            be,bn=B[par],B[(par+delta)%2]
            step=bn//gcd(bn,be)
            for q in range(step,isqrt(2000*bn//be)+1,step):
                a=q*q*be//bn
                d=a*(T[delta]-2)
                if a*a+1>=a*T[delta] or d>=2000**2:
                    break
                for e in range(6+par,len(T)-delta,2):
                    n=e+delta
                    if C[e]<=50:
                        continue
                    U=q*C[n]
                    if 2000*C[e]*43<=100*U or 4*10000**3*d**4<2*U:
                        break
                    gs=trace_gcd(d,T[e],be,C[e])
                    if 4*10000**3*d*d*gs*gs>=2*U:
                        yield n,e,q,d,gs


def bounds():
    L={}
    for i,b,w,d in moving(2000000):
        if d+max(0,Q(5,8)-w)**2/Q(31,10)>Q(1,3):
            continue
        L[i]=(L.get(i,(b,b))[0],b)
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
    L=bounds()
    assert max(b for a,b in L.values())<=10000
    for n,e,q,d,s in parameters():
        O=24*q*q*(T[n]-2)//B[n]+12*(T[e]-2)//B[e]
        low=max(100001,(100*q*C[n]+42)//43,isqrt((O-1)//4)+1)
        high=2000*C[e]-1
        if low>high:
            continue
        step=lcm(q*f.Hn[n],f.Hn[e])
        be=B[e]
        for i,(a,b) in L.items():
            if i>=n or s*b*max(C[n-1],C[n-2])*50<low:
                continue
            H=factors(e,i,s,b)
            if not H:
                continue
            R=(low+b-1)//b
            first=max(low*5//8-C[e]-(high*C[i])//a,(low+49)//50)
            last=(high*58)//100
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
                    minK=max(low,(100*l*C[j]+57)//58)
                    maxK=min(high,l*C[j]*50)
                    if F*b<minK or maxK<minK:
                        continue
                    for r in scales(F,basis,(minK+b-1)//b,maxK//a):
                        if (M[e]+r*M[i])%l:
                            continue
                        A=C[e]+l*C[j]+r*C[i]
                        st=lcm(U//gcd(U,r),z)
                        lowb=max(a,(minK+r-1)//r,(100*A+88*r)//(89*r))
                        highb=min(b,maxK//r,(8*A)//(5*r))
                        if highb<lowb or st>highb:
                            continue
                        K=gcd(W//r+M[i],M[i]*(T[i]-T[j])*(T[i]-T[e]))
                        if K<lowb or K%st:
                            continue
                        for b0 in scales(K,st,lowb,highb):
                            k=b0*r
                            if f.big(i,b0,2000000) or pow(B[n]*(k//q),k.bit_length(),k):
                                continue
                            for g,u in static(k,k-A):
                                if (g,u)==(12,12) or not final(n,e,q,k,i,b0,j,l,g,u):
                                    continue
                                yield ((e,k),(i,b0),(j,k//l)),n,q,(g,u)


def twelves():
    # Keep the two static rows when they could have field Q(sqrt(3)).
    P=[label((12,12,i,b)) for i,b,w,d in moving(2000000)
       if i<=3 and d+(Q(5,6)-w)**2/(Q(27,25)+Q(1,27))<Q(1,3)]
    assert len(P)==4
    for (g,u,i,b),n,e,j,q,l,k in f.two_free(P,2000,43):
        if k>100000 and j>=3 and final(n,e,q,k,i,b,j,l,g,u):
            yield ((e,k),(i,b),(j,k//l)),n,q,(g,u)


def run():
    A=list(twelves())
    S=sorted(set(trials()))
    print("Twelve, large scale, short I. Two twelves",len(A),"other ordered lists",len(S))
    D=[(p,y) for p in S+A for y in f.ordinary(*p)]
    print("  with ordinary",len(D))
    assert not D
    factors.cache_clear()


if __name__=="__main__":
    run()
