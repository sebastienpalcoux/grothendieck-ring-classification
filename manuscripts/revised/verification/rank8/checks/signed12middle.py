"""Discriminant 12, two supplementary signed pairs, 1/50000<t<=1/2000."""
from fractions import Fraction as Q
from itertools import product
from math import gcd, isqrt, lcm

from signed12four import f,B,T,C,M,indicators
from signed12tiny import possible,moving
from signedone import root
from signedtwelve import values


def statics(t,H):
    for g in range(4,19):
        for h in range(g,401):
            x=1-Q(1,g)-Q(1,h)
            if x>=Q(889,1000):
                break
            if not possible(g,h) or x<Q(5,8):
                continue
            def axes(a):
                for b in values(a,g==h):
                    if g==h==6 and b%2:
                        continue
                    R=2*(Q(b+2,a)-Q(1,2))**2
                    if b*b<=8*a and R<=H:
                        yield b,Q(b,a),R
            for (a,u,A),(b,v,D) in product(axes(g),axes(h)):
                if A+D>H or (g==h and a!=b):
                    continue
                r,p=1-u-v,8-a*u-b*v
                R=H-A-D
                if r<=0 or r*r>p*x or 2*(u*u+v*v)+r*r/3>1 or abs(2*x+r-2)>root(2*R)+H/4:
                    continue
                yield g,h,x,r,p,R


def long(x,r,t,p,u):
    return ((x-t-4*u)**2< Q(2,3) or x<=t+4*u) and (
        x+r-t-4*u-root((t+8*u)*p)<root(Q(2,3)))


def shortlabels(t,Y):
    H=4*(3*t+root(7*t))
    L=list(statics(t,H))
    assert not any(long(x,r,t,p,Q(1,Y)) for _,_,x,r,p,_ in L)
    for i,k,w,d in moving(Y):
        if 2*w+root(8*w)+root(H)<1:
            continue
        # 1/I = (w - sqrt(d))/2
        u=(w-root(d,False))/2
        for g,h,x,r,p,R in L:
            y=x-w
            if y<=Q(1,50) or 2*w+root(p*w)+root(R)<1 or not long(x,r,t,p,u):
                continue
            v=min(u,2*(y.denominator*t)**2/(y-t))
            if d+max(0,y-t-2*v)**2>=Q(1,3):
                continue
            rep=(0<x-2*w<=t)
            for A,D,q,e,c,z in indicators(i,k,rep):
                s=R-(q+2*w-1)**2
                if s<0 or p<c or abs(r-q+2*y-1)>root(s)+H/4:
                    continue
                if (r-q)**2>y*(p-c):
                    continue
                err=t+2*v+root((t+4*v)*(p-c))
                if all(3*(z+sg*e)**2+max(0,abs(y+sg*(r-q))-err)**2<Q(1,3)
                       for sg in (-1,1)):
                    yield g,h,i,k
                    break


def label(x):
    g,h,i,b=x
    y=1-Q(1,g)-Q(1,h)-Q(C[i],b)
    par=next(v for v in (0,1) if possible(g,h,(i+v)%2))
    if possible(g,h,(1+i+par)%2):
        par=None
    return x,y.numerator,y.denominator,lcm(g,h,b),par,i


def final(n,e,q,k,i,b,j,l,g,h):
    if max(i,j)<2 or k%b or k%l:
        return False
    r=k//b
    if r*B[e]%B[i] or l*B[e]%B[j] or (i,b)==(1,2) or (j,k//l)==(1,2):
        return False
    if (i,b)!=(j,k//l) and (b%f.H[i] or (k//l)%f.H[j]):
        return False
    if any((M[e]*T[e]**a+r*M[i]*T[i]**a+l*M[j]*T[j]**a)%k for a in (0,1,2)):
        return False
    if 24*q*q*(T[n]-2)//B[n]+12*(T[e]-2)//B[e]+12*r*r*(T[i]-2)//B[i]+12*l*l*(T[j]-2)//B[j]>4*k*k:
        return False
    return possible(g,h,(e+i+j)%2)


def spectra(L,tt=50000):
    for (g,h,i,b),n,e,j,q,l,k in f.two_free(L,tt,43):
        if k<2000*C[e] or not final(n,e,q,k,i,b,j,l,g,h):
            continue
        yield ((e,k),(i,b),(j,k//l)),n,q,(g,h)


def run():
    U=sorted(set(shortlabels(Q(1,2000),5000)))
    L=list(map(label,U))
    print("Twelve, t at most 1/2000",len(L),max(row[3] for row in L))
    S=list(spectra(L))
    print("  signed spectra",len(S))
    A=[(p,q) for p in S for q in f.ordinary(*p)]
    print("  with ordinary",len(A),A)
    assert not A


if __name__=="__main__":
    run()
