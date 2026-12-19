"""Signed dimension planes and completion of the other rows at eight."""
from collections import defaultdict
from functools import cache, lru_cache
from itertools import combinations_with_replacement as reps
from math import isqrt, lcm

from puquadratic import vectors
from silveronejoin import dimensions, mul


def dim(E):
    a,b=E
    opts=[]
    for y in range(isqrt(a//4)+1):
        for x in range(-isqrt(a//2),isqrt(a//2)+1):
            if y==0 and x<0:
                continue
            N=x*x-2*y*y
            if N and (a*x-2*y*b)%N==0 and (b*x-a*y)%N==0:
                opts.append((x,y))

    def sub(t):
        X=[opts[i] for i in t]
        return sum(x*x for x,y in X),sum(y*y for x,y in X),sum(x*y for x,y in X)

    buckets=defaultdict(list)
    for row in reps(range(len(opts)),3):
        buckets[sub(row)].append(row)
    for L in reps(range(len(opts)),4):
        h,g,d=sub(L)
        for R in buckets.get((a//2-1-h,a//4-g,b//2-d),()):
            if R[0]>=L[-1]:
                yield tuple(opts[i] for i in L+R)


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


@cache
def vv(m,t=1):
    return [(t,)+x for x in vectors(7,m-t*t)]


@lru_cache(256)
def nextrow(D,g,t=1):
    x,y=D
    x0,x1,x2,x3,x4,x5,x6,x7=x
    y0,y1,y2,y3,y4,y5,y6,y7=y
    return [h for h in vv(g,t) for a,b,c,d,e,r,q,l in [h]
            if a*x0+b*x1+c*x2+d*x3+e*x4+r*x5+q*x6+l*x7==0
            and a*y0+b*y1+c*y2+d*y3+e*y4+r*y5+q*y6+l*y7==0]


def gram(X,F,E,J,G):
    # K times the still missing orthogonal projector.
    def sig(A):
        x,b=A
        return (x*x-2*b*b)//2
    pairs=[E,J] if len(X)>2 else [E]
    K=lcm(*(dot(z,z) for z in F+G),*(sig(A) for A in pairs))
    rows=[(z,tuple(t*(K//dot(z,z)) for t in z)) for z in F+G]
    for h,(x,b) in enumerate(pairs):
        p,v=X[2*h:2*h+2]
        u=K//sig((x,b))
        rows.extend([(p,tuple(u*(x*t-2*b*d) for t,d in zip(p,v))),
                     (v,tuple(u*(2*x*d-2*b*t) for t,d in zip(p,v)))])
    def line(i):
        return tuple(K*(i==j)-sum(a[i]*b[j] for a,b in rows) for j in range(8))
    return K,[line(i) for i in range(8)]


def last(D,F,E,J,G):
    # Write the missing row as P+sqrt(2)H. Its conjugate gives the other.
    K,R=gram(D,F,E,J,G)
    x,b=J
    sj=x*x-2*b*b
    w=R[0][0]
    assert sj*w==2*x*K
    U=R[0]
    V=[(w*R[i][i]-U[i]*U[i])*sj for i in range(8)]
    d=[]
    for u in V:
        if u<0 or u%(8*K*K):
            return
        a=isqrt(u//(8*K*K))
        if a*a*8*K*K!=u:
            return
        d.append(a)
    i=next(t for t,v in enumerate(d) if v)
    r=[v if w*R[i][j]-U[i]*U[j]>=0 else -v for j,v in enumerate(d)]
    for sign in [1,-1]:
        H=tuple(a*sign for a in r)
        if any((sj*y+4*b*K*z)%(2*x*K) for y,z in zip(U,H)):
            continue
        P=tuple((sj*y+4*b*K*z)//(2*x*K) for y,z in zip(U,H))
        if dot(P,P)*2!=x or dot(P,H)*2!=b or any(dot(P,y) or dot(H,y) for y in D+F+G):
            continue
        yield D+(P,H),F,G



def frames(E,J,fs,kind):
    g=fs[-1]
    for vd in dim(E):
        D=tuple(zip((1,0),*vd))
        for x in nextrow(D,g//2):
            for y in nextrow(D,g//4,0):
                if dot(x,y) or next(t for t in y if t)<0:continue
                def rec(R):
                    if len(R)==2:
                        for X,R1,G in last(D,R,E,J,(x,y)):
                            yield X,R1,G
                    elif kind:
                        for t in nextrow(D,2,int(not R)):
                            if any(dot(t,r)for r in R+(x,y)):continue
                            if R and (next(j for j in t if j)<0 or any(a*b for a,b in zip(R[0],t))):continue
                            yield from rec(R+(t,))
                    else:
                        for t in nextrow(D,fs[len(R)]):
                            if any(dot(t,r) for r in R+(x,y)):continue
                            if R and fs[0]==fs[1] and R[0]>=t:continue
                            yield from rec(R+(t,))
                yield from rec(())

def integer(W,E,J,kind,sign):
    X,F,G=W
    K=lcm(*(dot(z,z) for z in F+G),(E[0]**2-2*E[1]**2)//2,(J[0]**2-2*J[1]**2)//2)
    for i,j,l in reps(range(1,8),3):
        def pair(G,d):
            x,y=G
            return (K//dot(x,x))*(x[i]*x[j]*x[l]+d*(x[i]*y[j]*y[l]+y[i]*x[j]*y[l]+y[i]*y[j]*x[l]))
        t=pair(G,2*sign)
        t+=pair(F,-1)if kind else sum((K//dot(z,z))*z[i]*z[j]*z[l] for z in F)
        for h,(r,z) in enumerate([E,J]):
            a,b=X[2*h:2*h+2]
            A,B=mul(mul((a[i],b[i]),(a[j],b[j])),(a[l],b[l]))
            t+=2*K//(r*r-2*z*z)*(r*A-2*z*B)
        if t%K:return False
    return True



def frames_check(L):
    for p,fs,R in L:
        n,e,j,q,l,k,A=p
        print("   ",(n,e,j,q,l,k),fs,len(R),end=" ")
        if k>112:
            assert (k,fs) in ((672,(4,4,14,14)),(840,(4,4,5,20)),(840,(4,4,8,8)))
            for W,gs in R:
                assert W==((6,k),)
                if gs.count(6)>sum(g>6 and g%3==0 for g in gs):
                    continue
                assert gs==(4,5,6,8,60,168)
                assert all((g//6+1)%3 for g in (60,168))
            print("six obstruction")
            continue
        assert (k,fs) in ((56,(4,4,8,8)),(112,(4,4,16,16)),(112,(4,8,8,8)))
        E,D,J,alpha=dimensions(p)
        count=good=0
        for kind in range(1+int(fs[0]==fs[1])):
            for W in frames(E,J,fs,kind):
                count+=1
                for sign in (1,-1):
                    if not integer(W,E,J,kind,sign):
                        continue
                    good+=1
                    assert k==112 and fs==(4,4,16,16) and sign==1
                    X,F,G=W
                    A=[X[0],X[2],G[0]]
                    if kind:
                        A.append(tuple(a+b for a,b in zip(*F)))
                    else:
                        A.extend(F)
                    assert len(set(tuple(a%2 for a in z) for z in A))==1
                    assert sum(a%2 for a in X[0])==4
                    assert R==[(((4,112),(1,14),(2,112)),(4,4)),
                               (((4,112),(1,28)),(4,8,8,8)),
                               (((4,112),(2,56),(2,28)),(4,8))]
        print("frames and integral choices",count,good)
