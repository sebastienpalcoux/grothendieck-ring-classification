"""Four signed pairs at eight. Exact calculation to scale 100000."""
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import lcm

from signed12end import parts
from signedhigh import trace_gcd
from signedone import divs
from silverdata import f,T,B,C,M,indicators,root,upper_inverse


def base(k):
    nmax=0
    for n in range(3,len(T)):
        if 100*C[n]<=51*k:
            nmax=n
        if T[n]-2>k*k:
            break
    for e in range(nmax):
        if k%f.Hn[e] or 2000*C[e]<=k or 34*C[e]**2>=k*k:
            continue
        for n in range(max(3,e+1),nmax+1):
            for q in divs(k):
                if 100*q*C[n]>51*k:
                    break
                if q*B[e]%B[n] or (k//q)%f.Hn[n]:
                    continue
                a=q*q*B[e]//B[n]
                if a*a+1>=a*T[n-e]:
                    break
                if 8*q*q*(T[n]-2)//B[n]>2*k*k or pow(B[n]*(k//q),k.bit_length(),k):
                    continue
                yield n,e,q


def gen(k,e,n):
    opts=sorted((k>=500 and f.big(i,b,500),i,b,w,m,c) for i,b,w,m,c in f.slots(k,e,n))
    bymass=defaultdict(list)
    for r in opts:
        bymass[r[3],r[4]%k].append(r)
    cap=4*k*k-8*(T[e]-2)//B[e]
    for z,A in enumerate(opts):
        big,i,I,a,d,v=A
        if big:
            break
        for G in opts[z:]:
            _,h,H,b,g,w=G
            if v+w>cap or a+b>=k-C[e]:
                continue
            for Z in bymass.get((k-C[e]-a-b,(-M[e]-d-g)%k),()):
                _,j,J,u,m,r=Z
                if G>Z or v+w+r>cap or max(i,j,h)<2:
                    continue
                P=((e,k),)+tuple(sorted(((i,I),(h,H),(j,J))))
                if any(sum((k//b)*M[x]*T[x]**l for x,b in P)%k for l in (1,2,3)):
                    continue
                yield P,cap-v-w-r


def small(first=2,last=100000):
    for k in range(first,last+1,2):
        pars=defaultdict(list)
        for n,e,q in base(k):
            pars[e].append((n,q))
        for e,nn in pars.items():
            for P,cap in gen(k,e,max(t[0] for t in nn)):
                j=P[-1][0]
                for n,q in nn:
                    if j<n and 16*q*q*(T[n]-2)//B[n]<=cap:
                        yield P,n,q


def necessary(p):
    P,n,q=p
    e,k=P[0]
    d=q*q*B[e]//B[n]*(T[n-e]-2)
    s=trace_gcd(d,T[e],B[e],C[e])
    for r,(i,b) in enumerate(P[1:]):
        L=lcm(*(a for z,(h,a) in enumerate(P[1:]) if z!=r))
        l=k//b
        m=l*l*B[e]//B[i]
        if (s*L)%l or (s*L*(T[e]-T[i]))%k or 4*d*d*(m-1)*L%(B[e]*k):
            return False
    return sum(i for i,b in P)%2==0 or len(set(P[1:]))<3


def quick(P,n,q,W,ss):
    e,k=P[0]
    t=Q(C[e],k)
    h=3*t+root(7*t*(1-t))
    if 8*sum((Q(1,g)-Q(1,8))**2 for g in ss if g%3)>h:
        return False
    if any((sum(M[d]*(k//w)*T[d]**a for d,w in W)-
            sum(M[d]*(k//w)*T[d]**a for d,w in P))%(2*k) for a in (1,2,3)):
        return False
    X=Q(1,2)-2*sum(Q(T[i]-2,B[i]*b*b) for i,b in W)
    I=sum(upper_inverse(i,b) for i,b in P)
    return 1-I-root(8*I)<=root(X)


def isolated(i,b):
    return i%2 and b%4==2


@lru_cache(None)
def blocks(P,fs):
    # Each pair is grouped by inertia. Every block has even size here.
    A=[(2,Q(C[i],b),isolated(i,b),0,0) for i,b in P]+[(1,Q(1,g),0,g==4,g==6) for g in fs]
    V=set()
    for z in parts(tuple(range(len(A)))):
        L=[]
        for subset in z:
            size,wt,u,h,s=map(sum,zip(*(A[j] for j in subset)))
            if size%2 or wt.denominator%2 or h>1 or (h and s) or ((s or u) and size>2):
                break
            L.append((size,wt))
        else:
            V.add(tuple(sorted(L)))
    return V


def zs(P,n,q):
    W=[Q(C[i],k) for i,k in P]
    t=W[0]
    O=Q(q*q*(T[n]-2),B[n]*P[0][1]**2)
    V=Q(1,2)-2*O
    R=4*(3*t+root(7*t))
    A=[]
    assert len(set(P))==4
    for j,(i,k) in enumerate(P):
        L=[]
        for a,b,u,e,c,v in indicators(i,k):
            if c+(1-u)**2/(1-W[j])>8:
                continue
            cost=2*(v+e)**2,2*(v-e)**2
            if max(cost)>V:
                continue
            h=(u+2*W[j]-(j!=0))**2
            if h>R:
                continue
            L.append((u,c,*cost,h,a,b))
        A.append(L)
    H=defaultdict(list)
    for z in A[0]:
        H[z[0],z[1]%2].append(z)
    for z,y,w in product(*A[1:]):
        if z[1]+y[1]+w[1]>8 or z[2]+y[2]+w[2]>V:
            continue
        r=1-z[0]-y[0]-w[0]
        for u in H[r,(-z[1]-y[1]-w[1])%2]:
            X=(u,z,y,w)
            if sum(l[0]**2 for l in X)>1 or sum(l[4] for l in X)>4*(r+2*t):
                continue
            if sum(l[1] for l in X)>8 or any(sum(l[j] for l in X)>V for j in (2,3)):
                continue
            yield tuple(l[5:] for l in X)


def run():
    S=[p for p in small() if necessary(p)]
    L=[(p,z) for p in S for z in f.ordinary(*p)]
    V=[(p,z) for p,z in L if quick(*p,*z) and blocks(p[0],())&blocks(*z)]
    A=sorted(set(p for p,z in V))
    print("Eight, k up to 100000. Signed spectra, joins, after blocks, distinct signed",
          len(S),len(L),len(V),len(A))
    J=[(p,z,len(list(zs(*p)))) for p,z in V if any(zs(*p))]
    print("  remaining spectra and number of indicators",J)
    assert J==[((((2,112),(1,4),(1,28),(2,16)),3,2),(((3,56),(1,8)),(4,8,8,14)),3)]


if __name__=="__main__":
    run()
