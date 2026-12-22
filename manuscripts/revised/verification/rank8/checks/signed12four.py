"""All three supplementary signed pairs, discriminant 12."""
from fractions import Fraction as Q
from functools import cache
from itertools import combinations, combinations_with_replacement as reps, product
from math import isqrt, lcm

from signedfour import data, mul
from signedsmall import Small
from signedone import root

f=Small(12)
C,T,B,M=f.C,f.T,f.B,f.M
Y=3000


def short(bound):
    # Each of the three supplementary masses exceeds 1/10.
    for i in range(1,len(T)):
        if f.big(i,1,bound):
            break
        for k in range(f.H0[i],10*C[i],f.H0[i]):
            if f.big(i,k,bound):
                break
            w,d=Q(C[i],k),Q(T[i]-2,B[i]*k*k)
            if d<Q(1,3) and (i,k)!=(1,2):
                yield i,k,w,d


@cache
def indicators(i,k,repeated):
    # Both coefficients of the value on Z are integral.
    x,b,n,w,v=data(i,k,3)
    out=[]
    h=isqrt(16*x)
    for a in range(-h,h+1):
        mid=b*a//x
        rad=isqrt(4*n//(3*x))+2
        for d in range(mid-rad,mid+rad+1):
            if not repeated and (x%6 or (d-x//6)%2 or (a-x//2)%2):
                continue
            if (a+d-x)%2:
                continue
            A,D=mul((a,d),(x,-b),3)
            cost=Q(2*(a*A+3*d*D),n)
            if cost>8:
                continue
            q,e=Q(2*A,n),Q(-2*D,n)
            if abs(q)>1 or 9*(v+abs(e))**2>=1:
                continue
            out.append((a,d,q,e,cost,v))
    return out


def one():
    for i,k,w,h in short(300):
        for a,d,q,e,cost,v in indicators(i,k,False):
            if q*q+(1-q)**2/3>1 or cost+(1-q)**2/(1-w)>8:
                continue
            err=Q(6,Y)+2*root(3*(8-cost)/Y)
            if all(3*(v+sg*e)**2+max(Q(0),abs(1-w+sg*(1-q))-err)**2/3<Q(1,3)
                   for sg in (1,-1)):
                yield i,k,a,d,q


def eligible(A,G):
    x=1-A[2]-G[2]
    return 0<x and A[3]+G[3]+Q(94,100)*x*x-4*x/Y<Q(1,3)


def labels():
    for A,G in reps(short(Y),2):
        if eligible(A,G):
            i,I,w,d=A
            h,H,z,b=G
            x=1-w-z
            yield (i,I,h,H),x.numerator,x.denominator,lcm(I,H),(i+h)%2,max(i,h)


def triples():
    for trip in reps(short(Y),3):
        t=1-sum(a[2] for a in trip)
        if t>0 and 16*t*t+sum(a[3] for a in trip)<Q(1,3):
            assert any(eligible(x,y) for x,y in combinations(trip,2))
            yield t


def tiny(L):
    # t <= 1/10000. Delta and epsilon are expressed in units of sqrt(3).
    t=Q(1,10000)
    H=4*(3*t+root(7*t))
    for (i,I,h,K),N,R,*_ in L:
        w,z=Q(C[i],I),Q(C[h],K)
        x=Q(N,R)
        rep=(i,I)==(h,K)
        for A in indicators(i,I,rep):
            a,b,q,e,cost,v=A
            if (2*w+q-1)**2>H:
                continue
            for D in indicators(h,K,rep):
                d,g,p,u,cc,s=D
                if (2*w+q-1)**2+(2*z+p-1)**2>H:
                    continue
                r=1-q-p
                if q*q+p*p+r*r/2>1 or cost+cc+r*r/x>8:
                    continue
                err=2*t+Q(2,Y)+2*root((8-cost-cc)*(t+Q(1,Y)))
                if all(3*((v+sg*e)**2+(s+sg*u)**2)+
                       max(0,abs(x+sg*r)-err)**2<Q(1,3) for sg in (1,-1)):
                    yield i,I,h,K,a,b,d,g


def reduced(L):
    for (i,I,h,H),n,e,j,q,l,k in f.two_free(L,10000,43):
        if not f.big(e,k,Y):
            continue
        J=k//l
        trip=((i,I),(h,H),(j,J))
        if max(i,h,j)<2 or any((k//a)*B[e]%B[b] for b,a in trip):
            continue
        if any(a%f.H[b] for b,a in trip if trip.count((b,a))==1):
            continue
        A=((e,k),)+trip
        if sum(M[b]*(k//a) for b,a in A)%k:
            continue
        if (2*Q(q*q*(T[n]-2),B[n]*k*k)
            +sum(Q(T[b]-2,B[b]*a*a) for b,a in A))>Q(1,3):
            continue
        yield A,n,q


def run():
    print("Twelve, four signed pairs, one small",list(one()))
    L=list(labels())
    print("  two small, max scale lcm, tiny",len(L),max(x[3] for x in L),list(tiny(L)))
    Z=list(triples())
    print("  three small, lower bound",len(Z),min(Z))
    A=[t for p in f.dimensions(Y) for t in f.four(*p)]
    D=list(reduced(L))
    print("  small E",len(A),A[:3])
    distinct=sorted(set(((pairs[0],)+tuple(sorted(pairs[1:])),n,q)
                        for pairs,n,q in D))
    print("  large E",len(D),distinct)
    joined=[(h,u) for h in A+distinct for u in f.ordinary(*h)]
    print("  compatible ordinary spectra",len(joined),[u for h,u in joined])
    assert all(h[0].count((4,42))==1 for h,u in joined)
    assert not any(r[2]==Q(1,3) for r in indicators(4,42,False))


if __name__=="__main__":
    run()
