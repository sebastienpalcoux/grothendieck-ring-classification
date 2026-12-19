"""Discriminant 12. The last two supplementary signed pairs."""
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import permutations,product

from signed12direct import moderate
from signed12four import B,C,M,T,f,indicators
from signed12join import mul,conj,power,one,sub,beta_j,dimensions
from signedfour import codegree
from signedone import root


def quick(p,y):
    P,n,q,fs=p
    W,ss=y
    (e,k)=P[0]
    t=Q(C[e],k)
    h=3*t+root(7*t*(1-t))
    if sorted(g for g in fs if g%2)!=sorted(g for g in ss if g%2):
        return False
    if 8*sum((Q(1,g)-Q(1,8))**2 for g in ss if g%3)>h:
        return False
    if sum(2*(Q(1,2)-Q(3,g))**2 if g%2 else
           2*max(0,Q(1,2)-Q(2,g)-root(Q(8,g)))**2 for g in fs)>4*h:
        return False
    def moment(A,a):
        return sum(M[d]*(k//w)*T[d]**a for d,w in A)
    return all((moment(W,a)-moment(P,a))%(2*k)==0 for a in (1,2,3))


def parts(S):
    if not S:
        yield ()
        return
    a=S[:1]
    for z in parts(S[1:]):
        yield (a,)+z
        for i in range(len(z)):
            yield z[:i]+(a+z[i],)+z[i+1:]


@lru_cache(None)
def blocks(P,fs,ordinary):
    # (size, reciprocal mass, number of fours, number of sixes)
    A=[(2,Q(C[i],b),0,0) for i,b in P]+[(1,Q(1,g),g==4,g==6) for g in fs]
    d=set()
    for z in parts(tuple(range(len(A)))):
        S=[]
        for row in z:
            t,w,l,h=map(sum,zip(*(A[i] for i in row)))
            if w.denominator%2 or (ordinary and l>1) or (h and l):
                break
            S.append((t,w,l,h))
        else:
            d.add(tuple(sorted(S)))
    return d


def dyad(p,y):
    P,n,q,fs=p
    W,ss=y
    if fs==(6,6) and P[1]!=P[2]:
        return False
    for z in blocks(P,fs,False):
        for y0 in blocks(W,ss,True):
            if len(y0)!=len(z):
                continue
            for b in permutations(y0):
                if all(j[:2]==i[:2] and not (j[2]*i[3]+i[2]*j[3]) for j,i in zip(z,b)):
                    return True
    return False


def Xvalues(p):
    P,n,q,G=p
    (e,k),(i,b),(j,g)=P
    r,l=k//b,k//g
    A=k-k//G[0]-k//G[1]
    L=A-q*C[n]
    alpha=dimensions((n,e,j,q,l,k,A))[3]
    assert G[0]<G[1]

    def stat(v):
        for i0 in range(v//(k//G[0])+1):
            j0,d=divmod(v-i0*(k//G[0]),k//G[1])
            if d==0:
                yield i0+1,j0+1

    def res(y,h):
        return 12*mul(y,conj(codegree(h,1,3)))[0]//B[h]

    def ok(beta,z,gg):
        X=(alpha,beta,z)
        for a,h in product(range(4),repeat=2):
            u=sum((k//b)*res(mul(power(y,a),power(conj(y),h)),i)
                  for (i,b),y in zip(P,X))
            if (u+6*sum(k//s*m**(a+h) for m,s in zip(gg,G)))%(6*k):
                return False
        for a,h in product(range(1,6),(-1,1,2)):
            u=0
            for (i,b),y in zip(P,X):
                t=sub(power((2,(1 if h>0 else -1)),abs(h)*i),one)
                u+=k//b*res(mul(power(y,a),t),i)
            if u%(6*k):
                return False
        return True

    for p0,beta in beta_j((n,e,i,q,r,k,A)):
        for m,z in beta_j((n,e,j,q,l,k,A-p0*r)):
            for gg in stat(L-p0*r-m*l):
                if ok(beta,z,gg):
                    yield alpha,beta,z,gg


def Zvalues(p):
    P,n,q,G=p
    (e,k),(i,b),(j,g)=P
    assert (i,b)!=(j,g) and G in ((4,8),(4,12))
    t,u,w=Q(C[e],k),Q(C[i],b),Q(C[j],g)
    H=Q(1,3)-2*Q(q*q*(T[n]-2),B[n]*k*k)
    S=defaultdict(list)
    for z in indicators(e,k,False):
        S[z[2]].append(z)
    for A,D in product(range(-2,3,2),range(-8,9,2)):
        h0=2*(Q(A+2,G[0])-Q(1,2))**2+2*(Q(D+2,G[1])-Q(1,2))**2
        p0=8-Q(A*A,G[0])-Q(D*D,G[1])
        R=1-Q(A,G[0])-Q(D,G[1])
        for X,Y in product(indicators(i,b,False),indicators(j,g,False)):
            if X[4]+Y[4]>p0:
                continue
            diff=h0+(X[2]+2*u-1)**2+(Y[2]+2*w-1)**2
            for Z in S[R-X[2]-Y[2]]:
                h=Z[2]+2*t
                if diff+h*h>4*h:
                    continue
                if p0-Z[4]-X[4]-Y[4] not in (0,2,4,6):
                    continue
                if any(3*sum((zz[5]+sg*zz[3])**2 for zz in (X,Y,Z))>H
                       for sg in (-1,1)):
                    continue
                yield A,D,X[:2],Y[:2],Z[:2]


def run():
    L=[(p,y) for p in moderate() for y in f.ordinary(*p)]
    A=[(p,y) for p,y in L if quick(p,y)]
    V=[(p,y) for p,y in A if dyad(p,y)]
    S=sorted(set(p for p,y in V))
    print("Twelve, ordinary join, quick, blocks, distinct signed",len(L),len(A),len(V),len(S))
    H=[(p,len(list(Xvalues(p)))) for p in S]
    print("  integral X tests",[(p,c) for p,c in H if c])
    print("  simultaneous indicator tests",sum(1 for p,c in H if c for _ in Zvalues(p)))
    assert not any(c and list(Zvalues(p)) for p,c in H)


if __name__=="__main__":
    run()
