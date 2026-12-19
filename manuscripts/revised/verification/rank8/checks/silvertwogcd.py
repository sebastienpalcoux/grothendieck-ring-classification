"""Ordinary first and second moments against signed trace divisibilities at eight."""
from fractions import Fraction as Q
from collections import Counter
from math import gcd,lcm,isqrt
from functools import lru_cache
from signedhigh import trace_gcd
from silverdata import f,primitive
from silvertwodirect import spectrum
from silvertwostatic import rows
from integral import factors

def constants(bound):
    T=[2,6]
    while len(T)<=bound:T.append(6*T[-1]-T[-2])
    B=[1+i%2 for i in range(len(T))]
    C=[isqrt((t+2)//b)for t,b in zip(T,B)]
    M=[x*(t-2)for t,x in zip(T,C)]
    return T,B,C,M

T,B,C,M=constants(1000)

@lru_cache(None)
def setting():
    S=set()
    for f,g,a,b,K,O in rows():
        if f%2 or g%2 or K<3:continue
        x=1-Q(1,f)-Q(1,g)
        S.add((x.numerator,x.denominator,lcm(f,g,2**K)))
    assert lcm(*(R for N,R,d in S))==100800
    return sorted(S)


def coarse(n,e,gm):
    # gm bounds the trace gcd at the current gap.
    W=sorted(((min(36*C[i],gcd(M[n],T[e]-T[i])),i)
              for i in range(1,n) if i!=e),reverse=True)
    Z=75*2000*gcd(M[n],M[e])
    if Z>2*C[n]:yield e,e
    for w,i in W:
        if w*Z<=2*C[n]:break
        yield e,i
    Z=75*gm
    for k,(w,i) in enumerate(W):
        if w*w*Z<=2*C[n]:break
        for v,j in W[k:]:
            if v*w*Z<=2*C[n]:break
            yield i,j


def parameters(n,e):
    for q in {1:(1,2),2:(1,3,5),4:(1,3)}[n-e]:
        if q*B[e]%B[n] or q*C[n]*1000>=2000*C[e]*353:continue
        a=q*q*B[e]//B[n]
        if a*a+1>=a*T[n-e]:continue
        d=a*(T[n-e]-2)
        yield q,trace_gcd(d,T[e],B[e],C[e])


def ranges():
    for n in range(6,1000):
        for h in (1,2,4):
            e=n-h
            if e<5 or 2000*C[e]<=100000:continue
            QG=list(parameters(n,e))
            if not QG:continue
            Zs=[1] if h==1 else sorted({b//gcd(b,4)for b in range(1,76)if 4*(T[n]-6)%b==0})
            for i,j in coarse(n,e,max(g for q,g in QG)):
                for q,g in QG:
                    for z in Zs:
                        a=q*M[n]*z
                        lo=max(100001,1000*q*C[n]//353+1)
                        hi=2000*C[e]-1
                        if lo>hi:continue
                        if e==i:
                            cap=2000*gcd(a,M[e])
                            if j!=e:cap*=min(36*C[j],gcd(a,T[e]-T[j]))
                            if cap>=lo:
                                yield n,e,i,j,q,lo,hi,a,a
                            continue
                        D,F=T[e]-T[i],T[e]-T[j]
                        m=gcd(a,g*D*(1 if i==j else F))
                        if m<lo or m%lcm(8,q):continue
                        u,w=gcd(m,g*F),gcd(m,g*D)
                        if min(36*C[i]*u,36*C[j]*w)<lo:continue
                        if 36**2*C[i]*C[j]*g*lcm(u,w)<lo**2:continue
                        if 36**2*C[i]*C[j]*g<lo:continue
                        def score(d,p):
                            return min(d*36*C[p]//lo,hi//C[p],d)
                        if score(w,j)<score(u,i):
                            yield n,e,j,i,q,lo,hi,w,m
                        else:
                            yield n,e,i,j,q,lo,hi,u,m


def remaining(d,v,L=()):
    if d==0:
        if v<0 and L.count(6)<=sum(1 for x in L if x>=12 and x%3==0):
            yield L
        return
    for x in range(L[-1]if L else 6,76,2):
        if Q(d,x)<=v:break
        yield from remaining(d-1,v-Q(1,x),L+(x,))
def lists():
    for t in (1,2):
        for L in remaining(8-2*t,Q(68 if t==1 else 44,100)):
            A=1-sum(Q(1,y)for y in L)
            for j in ([0]if t==1 else range(2,7)):
                H=Q(1,j)if j else Q(0)
                s=A-H
                if not 0<s<(Q(32,100)if not j else Q(353,1000)) or Q(9998,10000)*s*s+H*H/2>=Q(124,1000):continue
                yield s,L,j
def scales(S):
    for n in range(6,121):
        P=primitive(n)
        for s,L,j in S:
            if P//gcd(P,s.numerator)>=2000:continue
            m,w=divmod(C[n]*s.denominator,s.numerator)
            if w or m%f.Hn[n]:continue
            for e in range(max(5,n-7),n):
                for q in range(1,46):
                    k=m*q
                    if k>=2000*C[e]:break
                    if q*B[e]%B[n]:continue
                    a=q*q*B[e]//B[n]
                    if a*a+1>=a*T[n-e]:break
                    if k<=100000 or k%lcm(*L,2*j if j else 1,8) or pow(B[n]*m,q.bit_length(),q):continue
                    if any((q*M[n]*T[n]**z+(k//(2*j)*M[1]*6**z if j else 0))%k for z in range(4)):continue
                    yield n,e,q,k


# Small trial factors for the divisor intervals. Primality is checked in run().
P=(2,3,5,7,11,13,17,19,23,29,31,41,43,59,67,73,79,89,97,
   103,113,137,179,197,199,239,241,257,269,337,353,577,599,
   601,1009,1153,1409,2113,2281,5521,5741,6481,8297,11483,11777,
   13729,15607,22307,33461,33931,66923,209441,238321,665857,
   757793,1523089,2393857,2448769,1529035201,1535466241,
   967724510017,11276410240481,55780318173953)


def divis(N,low,high):
    if N<low or high<low:return
    a,b=(N+high-1)//high,N//low
    if min(b-a,high-low)<2001:
        if b-a<high-low:
            for d in range(a,b+1):
                if N%d==0:yield N//d
        else:
            for d in range(low,high+1):
                if N%d==0:yield d
        return
    reverse=b<high
    if reverse:low,high=a,b
    data=[]
    h=N
    for p in P:
        if h%p:continue
        d=1
        while h%p==0:
            d*=p
            h//=p
        data.append((p,d))
    if h>1:
        assert h<=10**12
        data.extend((p,p**v)for p,v in factors(h))
    def visit(k,x,R):
        if x>high or x*R<low:return
        if not k:
            yield N//x if reverse else x
            return
        p,d=data[k-1]
        y=1
        while y<=d and x*y<=high:
            yield from visit(k-1,x*y,R//d)
            y*=p
    yield from visit(len(data),1,N)


def inner(L):
    R=100800
    ctr=Counter()
    S=setting()
    for n,e,i,j,q,lo,hi,u,m in L:
        U,V=T[e]-T[j],T[i]-T[j]
        for r in divis(u,lo//(36*C[i])+1,hi//C[i]):
            ctr[0]+=1
            if r*B[e]%B[i] or r*r*B[e]==B[i]:continue
            A=C[e]+r*C[i]
            m1=gcd(m,R*(C[e]*U+r*C[i]*V))
            if m1<lo or m1<5001*r or m1%lcm(8,q,r):continue
            ctr[1]+=1
            m2=gcd(m1,M[e]+r*M[i],R*A)
            if 36*m2*C[j]<lo or 4*(A+m2*C[j])<3*lo:continue
            ctr[2]+=1
            for l in divis(m2,lo//(36*C[j])+1,hi//C[j]):
                if (M[e]+l*M[j])%r or l*B[e]%B[j] or l*l*B[e]==B[j]:continue
                H=gcd(m1,M[e]+r*M[i]+l*M[j],R*(A+l*C[j]))
                if H<lo or H<5001*max(l,r) or H%lcm(8,q,r,l):continue
                ctr[3]+=1
                for N,d,F in S:
                    k,y=divmod(d*(A+l*C[j]),N)
                    if y or not lo<=k<=hi or H%k or k%lcm(q,F,r,l) or k<5001*max(r,l):continue
                    yield n,e,q,k,i,r,j,l,N,d
    print("Divisors and successive moment tests",*[ctr[d]for d in range(4)])

def run():
    S=list(lists())
    A=sorted(set(scales(S)))
    print("Eight, no four at small ordinary masses. Lists, max numerator and scales",
          len(S),max(s.numerator for s,L,j in S),len(A))
    assert max(s.numerator for s,L,j in S)==109
    assert not any(list(spectrum(k,n,e,q))for n,e,q,k in A)
    assert all(factors(p)==((p,1),)for p in P)
    L=sorted(set(ranges()))
    print("Joint moment congruences, ranges and maximum index",len(L),max(n for n,*_ in L))
    assert not list(inner(L))


if __name__=="__main__":
    run()
