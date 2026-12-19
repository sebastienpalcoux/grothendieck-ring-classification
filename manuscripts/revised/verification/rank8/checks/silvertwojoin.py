"""Joining the ordinary and signed spectra and testing the local blocks."""
from collections import defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import permutations, product
from math import isqrt, lcm

from signed12end import parts
from signedone import root
from silverdata import B,C,T,M,f,upper_inverse
from silvertwodirect import moderate


def quick(p,y):
    P,n,q,fs=p
    W,ss=y
    e,k=P[0]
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
    return all((moment(W,a)-moment(P,a))%(2*k)==0 for a in (1,2,3,4,5))


@cache
def blocks(P,fs,ordinary):
    # At 2 each pair stays together.
    k=lcm(*(a for i,a in P),*fs)
    A=[(2,C[i]*(k//b),0,0,2*B[i]*b*b%32==16) for i,b in P]+[(1,k//g,g==4,g==6,g%2) for g in fs]
    ans=defaultdict(list)
    for z in parts(tuple(range(len(A)))):
        S=[]
        for row in z:
            t,w,l,h,y=map(sum,zip(*(A[i] for i in row)))
            w=Q(w,k)
            if w.denominator%2==0 or (ordinary and l>1) or (h and l) or (y and len(row)>1):
                break
            S.append((t,w,l,h,row))
        else:
            S=tuple(sorted(S))
            ans[tuple(a[:2] for a in S)].append(S)
    return ans

def dyad(p,y):
    P,n,q,fs=p
    W,ss=y
    for z,L in blocks(P,fs,False).items():
        for H in blocks(W,ss,True).get(z,()):
            for B0 in L:
                for L0 in permutations(H):
                    if all(j[:2]==i[:2] and not (j[2]*i[3]+i[2]*j[3]) for j,i in zip(L0,B0)):
                        return True
    return False

@cache
def stat(fs):
    def vals(g,h):
        if g%2:return (1,)
        k=min(isqrt(8*g),isqrt(g*g//2))
        if g==h and g%4==0 and g>=8:return range(-k,k+1)
        return range(-2*(k//2),k+1,2)
    g,h=fs
    L=[]
    x=1-Q(1,g)-Q(1,h)
    for a,b in product(vals(g,h),vals(h,g)):
        if g==h and (a<b or a!=b and (a%2 or b%2) and not g%2):continue
        r=1-Q(a,g)-Q(b,h)
        cost=Q(a*a,g)+Q(b*b,h)
        d=1-2*(Q(a*a,g*g)+Q(b*b,h*h))
        if r*r>3*d or r*r>x*(8-cost):continue
        D=2*((Q(a+2,g)-Q(1,2))**2+(Q(b+2,h)-Q(1,2))**2)
        L.append((a,b,r,8-cost,d,D))
    return L

@cache
def three(ss):
    # If a singleton has p||f at an inert prime, it needs a partner
    # whose local field is totally ramified and gives p-integral mass.
    for p in (3,5,11,13,19,29):
        for g in set(ss):
            if g%p or (g//p)%p==0 or ss.count(g)>1:continue
            if not any((Q(1,g)+Q(a,h)).denominator%p
                       for h in set(ss) if h!=g and h%p==0 for a in range(1,ss.count(h)+1)):
                return False
    return True


def opts(p,y):
    P,n,q,fs=p
    W,ss=(((n,P[0][1]//q),),()) if y is None else y
    if not three(ss) or not three(fs):return
    V=Q(1,2)-2*sum(Q(T[i]-2,B[i]*b*b) for i,b in W)
    t=Q(C[P[0][0]],P[0][1])
    h=3*t+root(7*t*(1-t))
    g,u=fs
    x=1-Q(1,g)-Q(1,u)
    L=sum(upper_inverse(*r) for r in P)
    for a,b,z,c,d,D in stat(fs):
        if z==0 and t!=1-x:continue
        if D>4*h:continue
        if x+z>root(3*V)+2*L+2*root(c*L):continue
        if fs==(4,4) and (a,b)==(2,0) and not any(len(J)>1 and (y is None or J in blocks(W,ss,True)) for J in blocks(P,fs,False)):continue
        bad=False
        for i,b0 in P:
            w=Q(C[i],b0)
            P1=L-upper_inverse(i,b0)
            if x-w+z>root(2*V)+2*P1+root(c*(w+4*P1)):bad=True;break
        if not bad:yield a,b,z,c,d,D


def fast(p,y):
    return any(opts(p,y))


def more(p,y):
    P,n,q,fs=p
    (e,k),(i,b),(j,h)=P
    A=k-k//fs[0]-k//fs[1]-q*C[n]
    if A<2*(k//b+k//h):return False
    t=Q(C[e],k)
    for a,c,z,u,v,D in opts(p,y):
        if fs[0]==4 and a==2 and P[1]!=P[2] and (fs[1]==4 or fs[1]%8!=4):
            U=upper_inverse(e,k)
            if t+root(Q(1,2))+2*U+2*root(8*U)<1:
                if q%2==0 or (n-e)%2:continue
                if any((k//w)%2==1 and e%2==i%2 for i,w in P[1:]):continue
                if fs[1]%2==0 and (k//fs[1])%2 and not e%2:continue
        yield a,c,z,u,v,D


def ready(p,y):
    return any(more(p,y))
