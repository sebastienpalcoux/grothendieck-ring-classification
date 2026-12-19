"""Unit coefficients on signed characters, at discriminant eight."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import product
from math import isqrt

from signedfour import codegree
from signedone import root
from silverdata import indicators
from signedsmall import Small

f=Small(8)
one=(1,0)


def conj(z):
    return z[0],-z[1]


def mul(z,w):
    return z[0]*w[0]+2*z[1]*w[1],z[0]*w[1]+z[1]*w[0]


def sub(z,w):
    return z[0]-w[0],z[1]-w[1]


def power(z,n):
    w=one
    for _ in range(n):
        w=mul(w,z)
    return w


def dimensions(p):
    n,e,j,q,l,k,A=p
    E=codegree(e,k,2)
    D=codegree(n,k//q,2)
    J=codegree(j,k//l,2)
    a,b=mul(E,conj(D))
    N=mul(D,conj(D))[0]
    assert a%N==b%N==0
    return E,D,J,(a//N,b//N)


def beta_j(p):
    n,e,j,q,l,k,A=p
    N=(A-q*f.C[n])//l
    # b=Tr(beta/P_j), test positivity at both embeddings.
    if j%2==0:
        for b in range(2,N+1,2):
            for u in range(-b//2,b//2+1):
                if 8*u*u<b*b:
                    yield b,mul(codegree(j,1,2),(b//2,u))
    else:
        for b in range(2,N+1,2):
            for u in range(-b,2*b+1):
                if (2*u-b)**2<2*b*b:
                    yield b,mul(codegree(j-1,1,2),(b//2+u,u))


def trace(p,a,b,r=0):
    # Test the two pair contributions at E,J plus r/k.
    n,e,j,q,l,k,A=p
    y=12*mul(conj(codegree(e,1,2)),a)[0]//f.B[e]
    z=12*mul(conj(codegree(j,1,2)),b)[0]//f.B[j]
    return (y+l*z+6*r)%(6*k)==0


def pretest(p,alpha,beta):
    n,e,j,q,l,k,A=p
    for r in range(6):
        x,y=power(alpha,r),power(beta,r)
        if not trace(p,sub(x,conj(x)),sub(y,conj(y))):
            return False
        for h in (-1,1,2):
            a=power((3,2 if h>0 else -2),abs(h)*e)
            b=power((3,2 if h>0 else -2),abs(h)*j)
            if not trace(p,sub(mul(x,a),x),sub(mul(y,b),y)):
                return False
    return True


def values(p,fs):
    n,e,j,q,l,k,A=p
    alpha=dimensions(p)[3]

    def rational_values(v,S):
        if len(S)==4:
            if v==0:
                yield S
            return
        m=k//fs[len(S)]
        for i in range(v//m+1):
            yield from rational_values(v-i*m,S+(i+1,))

    for b,beta in beta_j(p):
        if not pretest(p,alpha,beta):
            continue
        v=A-q*f.C[n]-b*l
        for G in rational_values(v,()):
            def check(a,h):
                x=mul(power(alpha,a),power(conj(alpha),h))
                y=mul(power(beta,a),power(conj(beta),h))
                return trace(p,x,y,sum((k//w)*t**(a+h) for w,t in zip(fs,G)))
            if all(check(a,h) for a,h in product(range(4),repeat=2)):
                yield beta,G




def pairs_ne(p,fs,L):
    n,e,j,q,l,k,A=p
    alpha=dimensions(p)[3]
    rest=list(fs);rest.remove(L);rest.remove(L)
    f0,g=rest
    for b,beta in beta_j(p):
        D=A-q*f.C[n]-b*l
        if D<2*(k//L) or not pretest(p,alpha,beta):continue
        for x in range(2,D//(2*(k//L))+2):
            for y in range(1,isqrt((x*x-1)//2)+1):
                for r in range(D//(k//f0)+1):
                    w,z=divmod(D-(2*x-2)*(k//L)-r*(k//f0),k//g)
                    if z or w<0:continue
                    def check(a,h):
                        X=mul(power(alpha,a),power(conj(alpha),h))
                        Y=mul(power(beta,a),power(conj(beta),h))
                        tr=2*mul(power((x,y),a),power((x,-y),h))[0]
                        return trace(p,X,Y,k//f0*(1+r)**(a+h)+k//g*(1+w)**(a+h)+k//L*tr)
                    if all(check(a,h)for a,h in product(range(4),repeat=2)):
                        yield beta,(x,y),(r+1,w+1)


def stat(fs):
    def row(g):
        if g%2:return [1]
        h=min(isqrt(8*g),isqrt(g*g//2))
        return range(-2*(h//2),h+1,2)
    for bs in product(*(row(g)for g in fs)):
        if any(fs[i]==fs[i+1] and bs[i]>bs[i+1] for i in range(3)):continue
        cost=sum(Q(w*w,g) for w,g in zip(bs,fs))
        if cost>8:continue
        x=1-sum(Q(w,g) for w,g in zip(bs,fs))
        d=1-2*sum(Q(w*w,g*g) for w,g in zip(bs,fs))
        if d*2<x*x:continue
        h=2*sum((Q(a+2,b)-Q(1,2))**2 for a,b in zip(bs,fs))
        yield bs,cost,x,d,h


def choices(p,fs):
    n,e,j,q,l,k,A=p
    t=Q(f.C[e],k)
    w=Q(l*f.C[j],k)
    h0=3*t+root(7*t*(1-t))
    U=Q(q*q*(f.T[n]-2),f.B[n]*k*k)
    for b,cost,x,d,h in stat(fs):
        if h>4*h0:continue
        bound=root(Q(1,2)-2*U)-root(Q(l*l*(f.T[j]-2),f.B[j]*k*k),False)
        bound+=2*root((8-cost)*Q(2*l*f.C[j],k*f.T[j]))
        if x>h0-2*t+bound:continue
        yield b,cost,x,d,h


def tests(p,fs,H):
    n,e,j,q,l,k,A=p
    t=Q(f.C[e],k)
    w=Q(l*f.C[j],k)
    U=Q(q*q*(f.T[n]-2),f.B[n]*k*k)
    L=list(choices(p,fs))
    if not L:return
    alpha=dimensions(p)[3]
    H0=4*(3*t+root(7*t*(1-t)))
    V=Q(1,2)-2*U
    ee=defaultdict(list)
    for X in indicators(e,k,False):
        a0,d0,q0,u0,c0,v0=X
        if q0+2*t<0 or 2*(v0+abs(u0))**2>V:continue
        z=(a0,d0)
        r=mul(sub(power((3,2),e),one),z)
        ee[q0,(2*mul(conj(codegree(e,1,2)),r)[0]//f.B[e])%k].append(X)
    for b,cost,x,d,h in L:
        for Y in indicators(j,k//l,False):
            a1,d1,q1,u,c1,v=Y
            q0=x-q1
            if c1+cost>8 or q1*q1+q0*q0>d:continue
            if (q0+2*t)**2+(q1+2*w-1)**2+h>4*(q0+2*t):continue
            r=mul(sub(power((3,2),j),one),(a1,d1))
            key=(q0,(-2*l*mul(conj(codegree(j,1,2)),r)[0]//f.B[j])%k)
            for a0,d0,q0,u0,c0,v0 in ee.get(key,()):
                dh=8-c1-c0-cost
                if dh<0 or any(2*((v+sg*u)**2+(v0+sg*u0)**2)>V for sg in (-1,1)):continue
                z,y=(a0,d0),(a1,d1)
                def check(s,h,g):
                    return trace(p,mul(sub(s,one),power(z,g)),
                    mul(sub(h,one),power(y,g)))
                if not all(check(power((3,2),e*r),power((3,2),j*r),g)
                for r,g in product((1,2),repeat=2)):
                    continue
                for beta,G in H:
                    assert G==(1,1,1,1)
                    if all(check(power(alpha,r),power(beta,r),g) for r,g in product((1,2),repeat=2)):
                        yield z,y,b,beta,dh


def statpair(fs,b,d):
# Z excess d can pay for an imaginary pair and/or a static K pair. Allow 4v²/g arbitrary for one K pair with equal b.
    G=[0]
    for i,g in enumerate(fs):
        if not (g%4 or g<8) and (g,b[i]) in list(zip(fs,b))[i+1:]:
            G.extend(Q(4*v*v,g) for v in range(1,isqrt(2*g)+1))
    return any(d>=r and (d-r)%2==0 for r in G)


def ok(p,fs,r,X):
    n,e,j,q,l,k,A=p
    W,gs=r
    z,y,b,beta,d=X
    if not statpair(fs,b,d):return 0
    h=Q(2*f.C[e]+2*mul(z,conj(codegree(e,1,2)))[0]//f.B[e],k)
    if sum(8*(Q(1,8)-Q(1,u))**2 for u in gs if u%3)>h or [w for w in gs if w%2]!=[w for w in fs if w%2]:return 1
    # W^r moment at signed and ordinary
    if any((sum((k//a)*f.M[i]*f.T[i]**h for i,a in W)-f.M[e]*f.T[e]**h-l*f.M[j]*f.T[j]**h)%(2*k) for h in range(1,6)):return 2
    O=sum(Q(f.T[i]-2,f.B[i]*b*b) for i,b in W)
    E,D,J,alpha=dimensions(p)
    def cost(I,z):
        a,b=I
        u,v=mul(conj(I),z)
        return [Q(8*(b-g*v)**2,(a*a-2*b*b)**2) for g in (-1,1)]
    if any(2*O+a+b>Q(1,2)for a,b in zip(cost(E,z),cost(J,y))):return 3
    return 4


def moments(R,V):
    assert not any(fs.count(L)==4 for p,fs,L in V)
    assert not any(list(pairs_ne(p,fs,L)) for p,fs,L in V)
    count=total=0
    out=[]
    for p,fs,W0 in R:
        H=list(values(p,fs))
        if not H:
            continue
        count+=1
        total+=len(H)
        assert sum(fs.count(g)//2 for g in set(fs) if g%4==0 and g>=8)<=1
        L=list(tests(p,fs,H))
        valid=sorted(set(r for r in W0 if any(ok(p,fs,r,X)==4 for X in L)))
        if valid:
            out.append((p,fs,valid))
    print("  rational X moments, spectra and choices",count,total)
    print("  with indicator and ordinary data, spectra and matches",len(out),sum(len(W) for p,fs,W in out))
    return out
