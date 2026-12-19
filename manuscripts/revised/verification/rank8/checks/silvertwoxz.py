"""Unit coefficient tests at discriminant eight with three signed pairs."""
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product, permutations
from math import isqrt

from silverdata import B,C,T,indicators
from silveronejoin import beta_j,dimensions,one,sub,conj,mul,power,codegree
from silvertwojoin import stat


@lru_cache(10000)
def unit(i):
    return codegree(i,1,2)

def res(z,i):
    return 2*mul(z,conj(unit(i)))[0]//B[i]

def xy(P,fs,k,L):
    g,h=fs
    for a in range(1,L//(k//g)+2):
        b,w=divmod(L-(a-1)*(k//g),k//h)
        if not w and (g!=h or b+1>=a):
            yield ((a,0),(b+1,0))
    if g==h and g%4==0 and g>=8 and not L%(2*(k//g)):
        a=1+L//(2*(k//g))
        for b in range(1,isqrt((a*a-1)//2)+1):
            yield (a,b),(a,-b)

def moments(P,k,u,z):
    i,b=P[u]
    r=k//b
    w=power((3,2),i)
    for h in (1,2,3):
        v=power(z,h)
        yield r*res(sub(v,conj(v)),i)%k
        for w0 in (w,conj(w)):
            yield r*res(mul(v,sub(w0,one)),i)%k

def xvalues(p):
    P,n,q,fs=p
    (e,k),(i,b),(j,h)=P
    r,l=k//b,k//h
    A=k-k//fs[0]-k//fs[1]
    E,D,J,alpha=dimensions((n,e,j,q,l,k,A))
    L=A-q*C[n]
    d=tuple(moments(P,k,0,alpha))
    def check(beta,z,G):
        for a,h in product(range(4),repeat=2):
            def v(x):return mul(power(x,a),power(conj(x),h))
            t=sum(k//g*res(v(x),i)for (i,g),x in zip(P,(alpha,beta,z)))
            t+=sum(k//g*v(x)[0]for g,x in zip(fs,G))
            if t%k:return False
        return True
    def small(i,r):
        return beta_j((n,e,i,q,r,k,A))
    V=defaultdict(list)
    for m,y in small(i,r):
        if m*r+2*l>L:continue
        key=tuple((-a-b)%k for a,b in zip(d,moments(P,k,1,y)))
        V[key].append((m,y))
    for o,z in small(j,l):
        if o*l+2*r>L:continue
        for m,y in V.get(tuple(moments(P,k,2,z)),()):
            R=L-m*r-o*l
            if R<0:continue
            for G in xy(P,fs,k,R):
                if check(y,z,G):yield alpha,y,z,G


def zg(p,R):
    P,n,q,fs=p
    g,h=fs
    (e,k),(i,b),(j,a)=P
    assert (i,b)!=(j,a)
    t=Q(C[e],k)
    U=min(sum(Q(T[r]-2,B[r]*s*s)for r,s in W) for W,S in R)
    V=Q(1,2)-2*U
    def I(r,s):
        for A,D,w,y,c,z in indicators(r,s):
            big=Q(k,s)*res(mul((A,D),sub(power((3,2),r),one)),r)
            if 2*(z+abs(y))**2<=V:
                yield (A,D),w,c,2*(z+y)**2,2*(z-y)**2,big%k
    L=defaultdict(list)
    for u,w,c,d,d1,y in I(e,k):
        if w+2*t>=0:L[w,y].append((u,c,d,d1))
    for Y,Z in product(I(i,b),I(j,a)):
        A,h0,c0,v0,u0,r=Y
        B0,h1,c1,v1,u1,s=Z
        if v0+v1>V or u0+u1>V or c0+c1>8:continue
        for f0,f1,z,c,d,H in stat(fs):
            w=z-h0-h1
            if w*w+h0*h0+h1*h1>d or c<c0+c1:continue
            if (w+2*t)**2+(h0+2*Q(C[i],b)-1)**2+(h1+2*Q(C[j],a)-1)**2+H>4*(w+2*t):continue
            for u,ce,ve,ue in L.get((w,(-r-s)%k),()):
                if v0+v1+ve>V or u0+u1+ue>V:continue
                cost=c-ce-c0-c1
                if cost<0:continue
                if not cost%2 and (f0-g)%2==0 and (f1-h)%2==0:
                    yield (u,A,B0,((f0,0),(f1,0))),w+2*t,max(v0+v1+ve,u0+u1+ue)
                if g==h and f0==f1 and g%4==0 and g>=8:
                    for v in range(1,isqrt(2*g)+1):
                        pay=Q(4*v*v,g)
                        if cost>=pay and not (cost-pay)%2:
                            yield (u,A,B0,((f0,v),(f1,-v))),w+2*t,max(v0+v1+ve,u0+u1+ue)


def xz(p,X,Z):
    P,n,q,fs=p
    e,k=P[0]
    for a,b,g,r in product(range(3),range(2),range(1,4),range(3)):
        def row(x,z,i):
            return mul(mul(mul(power(x,a),power(conj(x),b)),power(z,g)),power((3,2),i*r))
        w=sum(k//d*res(row(x,z,i),i)for (i,d),x,z in zip(P,X,Z))
        w+=sum(k//d*row(x,z,0)[0]for d,x,z in zip(fs,X[-1],Z[-1]))
        if w%k:return False
    return True


def comb(p,R,X):
    for Z,h,v in zg(p,R):
        L=[r for r in R if 2*sum(Q(T[i]-2,B[i]*b*b)for i,b in r[0])+v<=Q(1,2)
            and 8*sum((Q(1,8)-Q(1,x))**2 for x in r[1] if x%3)<=h]
        if not L:continue
        for u in X:
            for G in (set(permutations(u[-1]))if p[3][0]==p[3][1] else [u[-1]]):
                if Z[-1][0][1] and G[0]!=conj(G[1]):continue
                if G[0][1] and Z[-1][0]!=conj(Z[-1][1]):continue
                A=u[:3]+(G,)
                if xz(p,A,Z):
                    yield Z,A,L


