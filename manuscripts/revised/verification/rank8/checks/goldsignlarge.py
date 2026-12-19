"""Discriminant five. A short multiplier and two static positions."""
from goldsignmid import square,valid,spectra,Q,B,C,T,M,f
from bisect import bisect_left,bisect_right
from functools import lru_cache
from math import gcd,isqrt,lcm
from signedone import divs,scales
from goldsignone import parameters as pars

cap0=5000
def parameters():
    for n,e,q,d,s in pars(cap0,2000):
        if 2000*C[e]>10**5:
            yield n,e,q,d,s

def bounds():
    L={}
    for i in range(1,len(T)):
        if T[i]>240000:break
        a,b=2*C[i],min(100*C[i]-1,cap0)
        while b>=a and f.big(i,b,240000):b-=1
        if a<=b:L[i]=a,b
    return L

def static(k,U):
    if U<=0:return
    for g in range(4,min(43,2*k//U)+1):
        if k%g or U<=k//g or k%(U-k//g):continue
        h=k//(U-k//g)
        if square(g*h) or square(5*g*h):
            yield g,h
def final(n,e,q,k,i,b,j,l,g,u):
    return valid(((e,k),(i,b),(j,k//l)),(g,u),n,q)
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
        O=5*q*q*(T[n]-2)//B[n]
        low=max(100001,2*q*C[n],isqrt(O-1)+1)
        high=2000*C[e]-1
        if low>high:
            continue
        step=lcm(q*f.Hn[n],f.Hn[e])
        be=B[e]
        for i,(a,b) in L.items():
            if i>=n or s*b*max(C[n-1],C[n-2])*100<low:
                continue
            H=factors(e,i,s,b)
            if not H:
                continue
            R=(low+b-1)//b
            first=low//100+1
            last=high//2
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
                    minK=max(low,2*l*C[j])
                    maxK=min(high,l*C[j]*100-1)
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






def exceptional():
    for g in range(10,41,5):
        for i in range(1,6):
            for b in range(2*C[i],6*C[i]):
                if b%f.H[i]:continue
                y=1-Q(2,g)-Q(C[i],b)
                if y>Q(622,1000) or y<Q(1,60):continue
                yield (g,g,i,b),y.numerator,y.denominator,lcm(g,b),None,i

def run():
    D=list(exceptional())
    V=list(spectra(D,0,60))
    print('Five, equal multiples of five. Labels and spectra',len(D),len(V))
    assert len(D)==134 and not V
    R=list(trials())
    L=[z for z in R if z[-1]!=(5,5)]
    print('  rational static evaluations, before and after two fives',len(R),len(L))
    print(*L)
    assert L==[(((18,491940),(2,60),(17,3644)),22,3,(4,4))]

if __name__=='__main__':
    run()
