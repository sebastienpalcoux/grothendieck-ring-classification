"""Unit coefficients on signed characters, for signed12one.py."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import product
from math import isqrt

from signedfour import codegree
from signedone import root
from signed12four import indicators
from signedsmall import Small

f=Small(12)
one=(1,0)


def conj(z):
    return z[0],-z[1]


def mul(z,w):
    return z[0]*w[0]+3*z[1]*w[1],z[0]*w[1]+z[1]*w[0]


def sub(z,w):
    return z[0]-w[0],z[1]-w[1]


def power(z,n):
    w=one
    for _ in range(n):
        w=mul(w,z)
    return w


def dimensions(p):
    n,e,j,q,l,k,A=p
    E=codegree(e,k,3)
    D=codegree(n,k//q,3)
    J=codegree(j,k//l,3)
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
                if 12*u*u<b*b:
                    yield b,mul(codegree(j,1,3),(b//2,u))
    else:
        for b in range(1,N+1):
            for u in range(-b,2*b+1):
                if (2*u-b)**2<3*b*b:
                    yield b,mul(codegree(j-1,1,3),(b+u,u))


def trace(p,a,b,r=0):
    # Test the two pair contributions at E,J plus r/k.
    n,e,j,q,l,k,A=p
    y=12*mul(conj(codegree(e,1,3)),a)[0]//f.B[e]
    z=12*mul(conj(codegree(j,1,3)),b)[0]//f.B[j]
    return (y+l*z+6*r)%(6*k)==0


def pretest(p,alpha,beta):
    n,e,j,q,l,k,A=p
    for r in range(6):
        x,y=power(alpha,r),power(beta,r)
        if not trace(p,sub(x,conj(x)),sub(y,conj(y))):
            return False
        for h in (-1,1,2):
            a=power((2,1 if h>0 else -1),abs(h)*e)
            b=power((2,1 if h>0 else -1),abs(h)*j)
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


def zvalues(fs):
    # At this stage none of the static fields contains K.
    assert all(g<12 or fs.count(g)==1 or g%6 for g in fs)
    def stat(g):
        if g%2:
            return [1]
        h=min(isqrt(8*g),isqrt(g*g//2))
        return range(-2*(h//2),h+1,2)
    for b in product(*(stat(g) for g in fs)):
        if any(fs[i]==fs[i+1] and b[i]>b[i+1] for i in range(3)):
            continue
        cost=sum(Q(w*w,g) for w,g in zip(b,fs))
        x=1-sum(Q(w,g) for w,g in zip(b,fs))
        d=1-2*sum(Q(w*w,g*g) for w,g in zip(b,fs))
        if cost<=8 and 2*d>=x*x:
            yield b,cost,x,d


def compatible(p,fs,H):
    n,e,j,q,l,k,A=p
    E,D,J,alpha=dimensions(p)
    t=Q(f.C[e],k)
    w=Q(l*f.C[j],k)
    U=Q(q*q*(f.T[n]-2),f.B[n]*k*k)
    m=3*t+root(7*t)
    choices=[]
    for b,cost,x,d in zvalues(fs):
        h=sum(2*(Q(2+a,g)-Q(1,2))**2 for a,g in zip(b,fs))
        if h>4*m:
            continue
        bound=root(Q(1,3)-2*U)-root(Q(l*l*(f.T[j]-2),f.B[j]*k*k),False)
        bound+=2*root((8-cost)*Q(2*l*f.C[j],k*f.T[j]))
        if x<=m-2*t+bound:
            choices.append((b,cost,x,d,h))
    if not choices:
        return False
    assert k<=20000
    ee=defaultdict(list)
    for z in indicators(e,k,False):
        ee[z[2],z[4]%2].append(z)
    for bs,cost,x,d,h in choices:
        for Y in indicators(j,k//l,False):
            a1,d1,q1,u,c1,v=Y
            if c1+cost>8 or q1*q1+(x-q1)**2>d:
                continue
            for X in ee.get((x-q1,(-c1-cost)%2),()):
                a0,d0,q0,u0,c0,v0=X
                if c1+c0+cost>8:
                    continue
                if any(2*U+3*((v+sg*u)**2+(v0+sg*u0)**2)>Q(1,3)
                       for sg in (-1,1)):
                    continue
                if (q0+2*t)**2+(q1+2*w-1)**2+h>4*(q0+2*t):
                    continue
                z,y=(a0,d0),(a1,d1)
                def check(s,h,g):
                    return trace(p,mul(sub(s,one),power(z,g)),
                                  mul(sub(h,one),power(y,g)))
                if not all(check(power((2,1),e*r),power((2,1),j*r),g)
                           for r,g in product((1,2),repeat=2)):
                    continue
                for beta,G in H:
                    assert G==(1,1,1,1)
                    if all(check(power(alpha,r),power(beta,r),g)
                           for r,g in product((1,2),repeat=2)):
                        return True
    return False


def moments(U):
    out=[]
    sizes=[0,0]
    for p,fs in U:
        H=list(values(p,fs))
        if not H:
            continue
        assert all(G==(1,1,1,1) for beta,G in H)
        sizes[0]+=1
        sizes[1]+=len(H)
        if compatible(p,fs,H):
            out.append((p,fs))
    print("  after X, X values, after Z",*sizes,len(out))
    print("  remaining signed spectra",sorted(out))
    return out
