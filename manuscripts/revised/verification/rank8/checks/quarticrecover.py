"""Positive quartic case, bounded dimension. Recovering the tables.

No ansatz on auxiliary character fields. We complete the projection
onto the dimension field, and then the symmetric three-index tensor
by a bounded search in a three-dimensional affine space.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import permutations, product, combinations, combinations_with_replacement
from math import lcm, isqrt, prod

from quartic_field import ONE, plus, minus, scale, divide, sphere, hnf
from quartic import intersect
from quarticlow import pair_values, spectra


def lattice(D,V):
    """Pair integrally with elements zero on all supplementary characters."""
    K=D.K
    axes=set(v.i for v in V)
    U=D.units
    if not axes:
        Z=[minus(u,ONE) for u in U[1:]]
    elif len(axes)==1:
        i,=axes
        j,k=[r for r in (1,2,3) if r!=i]
        Z=[minus(U[i],ONE),minus(U[j],U[k])]
    else:
        i,j=sorted(axes)
        k=6-i-j
        Z=[minus(plus(U[k],ONE),plus(U[i],U[j])),
           K.mul(minus(U[i],ONE),minus(U[j],ONE))]
    if len(axes)==len(V):
        for v in V:
            if len(axes)==1:
                T=U[1 if v.i!=1 else 2]
            else:
                T=U[next(i for i in axes if i!=v.i)]
            Z.append(K.mul(minus(T,ONE),plus(minus(K.mul(T,T),scale(T,v.r)),ONE)))
    for u in U[1:]:
        W=list(Z)
        for _ in range(3):
            W=[K.mul(y,u) for y in W]
            Z+=W
    return intersect(K,Z,lambda x,y:D.trace(K.mul(x,y)))


def start_order(D,V,F):
    K=D.K
    Z=list(D.units)+[D.w]+[divide(D.w,f) for f in set(F)]
    for v in V:
        for a in pair_values(K,v):
            Z.append(divide(K.mul(D.w,a),v.v*v.m*v.m))
    H=tuple(hnf(Z))
    while True:
        J=tuple(hnf(list(H)+[K.mul(x,y) for i,x in enumerate(H) for y in H[i:]]))
        if J==H:
            break
        H=J
    assert len(H)==4
    P=prod(F)*prod(v.v*v.m*v.m for v in V)
    M=lcm(*F,*(v.m for v in V))
    return H,P,M


def adjoin(K,H,x):
    for _ in range(3):
        J=tuple(hnf(list(H)+[K.mul(y,x) for y in H]))
        if J==H:
            break
        H=J
    return H


def possible(D,H,P,M):
    # Discriminant in coordinates whose common denominator is 16.
    disc=prod(D.K.diagonal)*prod(x[i] for i,x in enumerate(H))**2//(2**24)
    return disc*P%D.n==0 and all((D.trace(y)*M).denominator==1 for y in H)


def columns(D,V,M):
    K=D.K
    B=lattice(D,V)
    for v in sphere(B,lambda x,y:D.trace(K.mul(x,y)),True):
        if K.sign(minus(v,ONE))<=0:
            continue
        if any(K.sign(minus(v,g))<=0 or K.sign(plus(v,g))<0 for g in K.orbit(v)[1:]):
            continue
        y=K.adjugate(v)
        n=K.mul(v,y)[0]//16
        if D.n%n:
            continue
        A=K.mul(D.w,y)
        if any(t%n for t in A) or not K.integral(divide(A,n)):
            continue
        if (D.trace(v)*M).denominator==1:
            yield v


def outer(v):
    a,b,c,d=v
    return a*a,a*b,a*c,a*d,b*b,b*c,b*d,c*c,c*d,d*d


def target(D):
    # 16^2 times the inverse metric, minus the unit contribution.
    K=D.K
    E=[tuple(16*int(i==j) for j in range(4)) for i in range(4)]
    A=[[D.trace(K.mul(x,y)) for x in E]+[Q(int(i==j)*256) for j in range(4)]
       for i,y in enumerate(E)]
    for i in range(4):
        A[i]=[t/A[i][i] for t in A[i]]
        for j in range(4):
            if j!=i:
                A[j]=[x-A[j][i]*y for x,y in zip(A[j],A[i])]
    T=[A[i][4+j] for i,j in combinations_with_replacement(range(4),2)]
    assert all(v.denominator==1 for v in T)
    return tuple(int(x)-y for x,y in zip(T,outer(ONE)))


def psd(R,n):
    """Positive semidefinite of rank at most n by Schur complements."""
    a,b,c,d,e,f,g,h,i,j=R
    if min(a,e,h,j)<0:
        return False
    if a==0:
        if b or c or d:
            return False
    else:
        e,f,g,h,i,j=a*e-b*b,a*f-b*c,a*g-b*d,a*h-c*c,a*i-c*d,a*j-d*d
        n-=1
        if min(e,h,j)<0 or n<0:
            return False
    if e==0:
        if f or g:
            return False
    else:
        h,i,j=e*h-f*f,e*i-f*g,e*j-g*g
        n-=1
        if min(h,j)<0 or n<0:
            return False
    if h==0:
        return i==0 and n>=int(j!=0)
    w=h*j-i*i
    return w>=0 and n>=1+int(w!=0)


def frames(D,V,F):
    K=D.K
    H,P,M=start_order(D,V,F)
    if not possible(D,H,P,M):
        return
    @cache
    def enlarge(H,x):
        J=adjoin(K,H,x)
        if possible(D,J,P,M):
            return J
    L=sorted(columns(D,V,M),key=lambda v:-v[0]**2)
    A=list(map(outer,L))
    index={v:i for i,v in enumerate(A)}
    assert len(index)==len(L)

    def rec(R,allowed,n,H):
        if n==1:
            i=index.get(R)
            if i is not None and i in allowed and enlarge(H,L[i]):
                yield (L[i],)
            return
        U=[]
        for i in allowed:
            if A[i][0]>R[0]:
                continue
            S=tuple(a-b for a,b in zip(R,A[i]))
            if not psd(S,n-1):
                continue
            J=enlarge(H,L[i])
            if J:
                U.append((i,S,J))
        B=[i for i,S,J in U]
        for k,(i,S,J) in enumerate(U):
            if A[i][0]*n<R[0]:
                break
            for T in rec(S,B[k:],n-1,J):
                yield (L[i],)+T
    yield from rec(target(D),list(range(len(L))),7,H)


I=tuple(range(8))
J=I[1:]
PAIRS=list(combinations_with_replacement(J,2))
TRIPLES=list(combinations_with_replacement(J,3))


def stars(X):
    blocks=[tuple(i for i in I if X[i]==x) for x in sorted(set(X))]
    for u in product(*(permutations(t) for t in blocks)):
        A=list(I)
        for t,w in zip(blocks,u):
            for j,q in zip(t,w):
                A[j]=q
        if all(A[A[i]]==i for i in I):
            yield tuple(A)


def pivots(X):
    """Use four independent nonunit columns for the dimension equation."""
    for ix in combinations(J,4):
        jy=[0]+[u for u in J if u not in ix]
        T=[list(map(Q,(X[j][i] for j in ix+tuple(jy))))+
           [Q(int(i==k)) for k in range(4)] for i in range(4)]
        for i in range(4):
            z=next((j for j in range(i,4) if T[j][i]),None)
            if z is None:
                break
            T[i],T[z]=T[z],T[i]
            T[i]=[t/T[i][i] for t in T[i]]
            for j in range(4):
                if j!=i:
                    T[j]=[a-T[j][i]*b for a,b in zip(T[j],T[i])]
        else:
            L=lcm(*(a.denominator for r in T for a in r))
            return ix,jy,L,[[int(a*L) for a in r] for r in T]
    raise AssertionError("Nonunit columns do not span")


def options(D,X,ix,jy,L,T,Y,R,B,i,j,star):
    K=D.K
    h=K.mul(X[i],X[j])
    v=int(star[i]==j)
    lo=[v]
    hi=[v]
    for a in J:
        p=Y[tuple(sorted((i,j,a)))]
        b=B*R[i]*R[j]*R[a]
        k=isqrt(int(b*p.denominator**2))
        lo.append(max(0,-((k-p.numerator)//p.denominator)))
        hi.append((k+p.numerator)//p.denominator)
    if any(a>b for a,b in zip(lo,hi)):
        return
    z=[v]+[0]*7
    for u in product(*(range(lo[a],hi[a]+1) for a in jy[1:])):
        for j0,w0 in zip(jy[1:],u):
            z[j0]=w0
        for a,r in zip(ix,T):
            w=sum(t*g for t,g in zip(r[8:],h))-sum(t*z[c] for t,c in zip(r[4:8],jy))
            if w%L or w//L<lo[a] or w//L>hi[a]:
                break
            z[a]=w//L
        else:
            if sum(w*w for w in z)-D.trace(K.mul(h,h))<=B*R[i]*R[j]:
                yield tuple(z)


def compatible(M,U):
    """Combine single products by consistency of the symmetric tensor."""
    if not U:
        yield M
        return
    y=min(U,key=lambda s:len(U[s]))
    for Z in U[y]:
        T={}
        for u,W in U.items():
            if u==y:
                continue
            T[u]=[w for w in W if all(k not in Z or v==Z[k] for k,v in w.items())]
            if not T[u]:
                break
        else:
            yield from compatible(M|Z,T)


def complete(D,V,F,X,C):
    K=D.K
    if len(set(V))==len(V) and len(set(F))==len(F):
        t=D.n*K.disc*prod(F)*prod(z.v*K.ds[z.i-1] for z in V)
        if isqrt(t)**2!=t:
            return
    C['after discriminant']+=1
    R=[1-D.trace(K.mul(a,a)) for a in X]
    B=max(F+tuple(v.X*v.m for v in V))
    ix,jy,L,T=pivots(X)
    Y={(i,j,k):D.trace(K.mul(K.mul(X[i],X[j]),X[k])) for i,j,k in TRIPLES}
    for st in stars(X):
        C['stars']+=1
        H={g:min(g,tuple(sorted(st[j] for j in g))) for g in TRIPLES}
        A={}
        for i,j in PAIRS:
            W=options(D,X,ix,jy,L,T,Y,R,B,i,j,st)
            P=[H[tuple(sorted((i,j,k)))] for k in J]
            Z=[dict(zip(P,w[1:])) for w in W if len(set(zip(P,w[1:])))==len(set(P))]
            if not Z:
                break
            A[i,j]=Z
        else:
            C['all products']+=1
            for M in compatible({},A):
                C['tensors']+=1

                def n(i,j,k):
                    if i*j==0:
                        return int(i+j==k)
                    if not k:
                        return int(st[i]==j)
                    return M[H[tuple(sorted((i,j,st[k])))]]

                N=[[[n(i,j,k) for k in I] for j in I] for i in I]
                if any(sum(N[i][j][l]*N[l][k][a]-N[j][k][l]*N[i][l][a] for l in I)
                       for i,j,k,a in product(I,repeat=4)):
                    continue
                C['associative']+=1
                actual=sum(q*q for r in N for b in r for q in b)-D.w[0]//4
                required=sum(F)+sum(v.m*v.X for v in V)
                yield (K.ds,D.w[0],actual,required)


def run():
    A=Counter()
    C=Counter()
    seen=[]
    for D,V,F in spectra(A):
        T=list(frames(D,V,F))
        if T:
            C['profiles']+=1
        C['frames']+=len(T)
        for X in T:
            seen.extend(complete(D,V,F,(ONE,)+X,C))
    print("Positive quartic, rays, scales, moments, 0/1/2 pairs",
          *(A[i] for i in ('rays','scales','moments',0,1,2)))
    print("  profiles, frames, discriminant, dualities, all products, tensors, associative",
          *(C[i] for i in ('profiles','frames','after discriminant','stars','all products','tensors','associative')))
    print("  fields, four times trace, actual, required",sorted(seen))
    assert (A['rays'],A['scales'],A['moments'],A[0],A[1],A[2])==(
        472801,4336,3480,169,92,28)
    assert (C['profiles'],C['frames'],C['after discriminant'],C['stars'],
            C['all products'],C['tensors'],C['associative'])==(30,330,264,361,12,8,4)
    assert all(x!=y for ds,a,x,y in seen)


if __name__=="__main__":
    run()
