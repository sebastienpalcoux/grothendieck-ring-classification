"""Signed dimension planes and completion of the other rows at twelve."""
from collections import defaultdict
from functools import cache, lru_cache
from itertools import combinations_with_replacement as reps
from math import isqrt, lcm

from puquadratic import vectors
from signed12join import dimensions, mul


def dim(E):
    a,b=E
    opts=[]
    for y in range(isqrt(a//6)+1):
        for x in range(-isqrt(a//2),isqrt(a//2)+1):
            if y==0 and x<0:
                continue
            N=x*x-3*y*y
            if N and (a*x-3*y*b)%N==0 and (b*x-a*y)%N==0:
                opts.append((x,y))

    def sub(t):
        X=[opts[i] for i in t]
        return sum(x*x for x,y in X),sum(y*y for x,y in X),sum(x*y for x,y in X)

    buckets=defaultdict(list)
    for row in reps(range(len(opts)),3):
        buckets[sub(row)].append(row)
    for L in reps(range(len(opts)),4):
        h,g,d=sub(L)
        for R in buckets.get((a//2-1-h,a//6-g,b//2-d),()):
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


def setup(D,kind):
    if kind==0:
        yield ()
    elif kind==-1:  # Gaussian pair x +/- iy at four
        for x in nextrow(D,2):
            for y in nextrow(D,2,0):
                if sum(y) or next(i for i in y if i)<0 or dot(x,y):
                    continue
                if not any(u and v for u,v in zip(x,y)):
                    yield (x,y)
    else:  # (x +/- sqrt(5)y)/2 at five
        assert kind==5
        for x in nextrow(D,10,2):
            for y in nextrow(D,2,0):
                if next(i for i in y if i)<0 or dot(x,y):
                    continue
                if all((u+v)%2==0 for u,v in zip(x,y)):
                    yield (x,y)


def frames(E,J,fs,kind):
    for vd in dim(E):
        D=tuple(zip((1,0),*vd))
        for G in setup(D,kind):
            lengths={0:fs,-1:fs[2:],5:(4,20)}[kind]
            h=tuple(i for i in range(2,8) if vd[i-1]==vd[i-2]
                    and all(a[i-1]==a[i] for a in G))

            def rec(F,hr):
                if len(F)==len(lengths):
                    yield from last(D,F,E,J,G)
                    return
                k=lengths[len(F)]
                if k==100:
                    yield from other(D,F,E,J)
                    return
                for z in nextrow(D,k):
                    if F and k==lengths[len(F)-1] and F[-1]>=z:
                        continue
                    if any(z[i-1]>z[i] for i in hr):
                        continue
                    if any(dot(z,w) for w in G+F):
                        continue
                    yield from rec(F+(z,),tuple(i for i in hr if z[i-1]==z[i]))
            yield from rec((),h)


def gram(X,F,E,J,G):
    # K times the still missing orthogonal projector.
    def sig(A):
        x,b=A
        return (x*x-3*b*b)//2
    pairs=[E,J] if len(X)>2 else [E]
    K=lcm(*(dot(z,z) for z in F+G),*(sig(A) for A in pairs))
    rows=[(z,tuple(t*(K//dot(z,z)) for t in z)) for z in F+G]
    for h,(x,b) in enumerate(pairs):
        p,v=X[2*h:2*h+2]
        u=K//sig((x,b))
        rows.extend([(p,tuple(u*(x*t-3*b*d) for t,d in zip(p,v))),
                     (v,tuple(u*(3*x*d-3*b*t) for t,d in zip(p,v)))])
    def line(i):
        return tuple(K*(i==j)-sum(a[i]*b[j] for a,b in rows) for j in range(8))
    return K,[line(i) for i in range(8)]


def other(D,F,E,J):
    # Short pair first, then recover a row of codegree 100 from the unit.
    assert J==(24,12)
    for a in nextrow(D,12):
        if any(dot(a,r) for r in F):
            continue
        for b in nextrow(D,4,0):
            if dot(a,b)!=6 or any(dot(b,r) for r in F):
                continue
            X=D+(a,b)
            K,R=gram(X,F,E,J,())
            if any(100*t%K for t in R[0]):
                continue
            r=tuple(100*t//K for t in R[0])
            if r[0]==1 and dot(r,r)==100 and all(dot(r,w)==0 for w in X+F):
                yield X,F+(r,),()


def last(D,F,E,J,G):
    # Write the missing row as P+sqrt(3)H. Its conjugate gives the other.
    K,R=gram(D,F,E,J,G)
    x,b=J
    sj=x*x-3*b*b
    w=R[0][0]
    assert sj*w==2*x*K
    U=R[0]
    V=[(w*R[i][i]-U[i]*U[i])*sj for i in range(8)]
    d=[]
    for u in V:
        if u<0 or u%(12*K*K):
            return
        a=isqrt(u//(12*K*K))
        if a*a*12*K*K!=u:
            return
        d.append(a)
    i=next(t for t,v in enumerate(d) if v)
    r=[v if w*R[i][j]-U[i]*U[j]>=0 else -v for j,v in enumerate(d)]
    for sign in [1,-1]:
        H=tuple(a*sign for a in r)
        if any((sj*y+6*b*K*z)%(2*x*K) for y,z in zip(U,H)):
            continue
        P=tuple((sj*y+6*b*K*z)//(2*x*K) for y,z in zip(U,H))
        if dot(P,P)*2!=x or dot(P,H)*2!=b or any(dot(P,y) or dot(H,y) for y in D+F+G):
            continue
        yield D+(P,H),F,G


def integer(W,E,J,kind):
    X,F,G=W
    K=lcm(*(dot(z,z) for z in F+G),
          (E[0]**2-3*E[1]**2)//2,(J[0]**2-3*J[1]**2)//2,
          20 if kind==5 else 1)
    g=[(K//dot(z,z),z) for z in F]
    if G:
        x,y=G
    for i,j,l in reps(range(1,8),3):
        t=sum(u*F0[i]*F0[j]*F0[l] for u,F0 in g)
        for h,(r,z) in enumerate([E,J]):
            a,b=X[2*h:2*h+2]
            A,B=mul(mul((a[i],b[i]),(a[j],b[j])),(a[l],b[l]))
            t+=2*K//(r*r-3*z*z)*(r*A-3*z*B)
        if kind==5:
            t+=K//20*(x[i]*x[j]*x[l]+5*(x[i]*y[j]*y[l]+y[i]*x[j]*y[l]+y[i]*y[j]*x[l]))
        elif kind==-1:
            t+=K//2*(x[i]*x[j]*x[l]-(x[i]*y[j]*y[l]+y[i]*x[j]*y[l]+y[i]*y[j]*x[l]))
        if t%K:
            return False
    return True


def frames_check(L):
    ns=0
    for p,fs in sorted(L):
        E,D,J,al=dimensions(p)
        if fs==(4,6,6,8):
            assert p[1:3]==(0,5)
            continue  # excluded at the single imaginary pair in the text
        if fs==(4,5,5,20):
            kinds=[5]
        elif fs[:2]==(4,4):
            assert fs[2:] in [(10,15),(10,10),(8,8),(6,6)]
            kinds=[0,-1]
        else:
            assert fs in [(4,5,6,20),(4,5,5,100)]
            kinds=[0]
        for kind in kinds:
            count=0
            for W in frames(E,J,fs,kind):
                count+=1
                assert not integer(W,E,J,kind)
            ns+=count
            if count:
                print("  signed completions",p[5],fs,kind,count)
    print("  signed completions, integral",ns,0)
