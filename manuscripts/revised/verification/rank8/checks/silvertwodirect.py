"""Discriminant eight, two supplementary signed pairs at moderate scale."""
from collections import defaultdict
from functools import lru_cache


from silverdata import f,T,C,B,M
from math import lcm
from signedhigh import trace_gcd
from silvertwotiny import square
from signedone import divs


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
    if 16*q*q*(T[n]-2)//B[n]+8*(T[e]-2)//B[e]+8*r*r*(T[i]-2)//B[i]+8*l*l*(T[j]-2)//B[j]>4*k*k:
        return False
    if g!=h and (i,b)!=(j,k//l) and not square(2*B[e]*B[i]*B[j]*g*h):
        return False
    if not (square(g*h) or square(2*g*h)):
        return False
    if q:
        d=q*q*B[e]//B[n]*(T[n-e]-2)
        gs=trace_gcd(d,T[e],B[e],C[e])
        m=g if g==h and g%4==0 and g>=8 else 1
        for i0,l0,A in [(i,r,k//l),(j,l,b)]:
            L=lcm(m,A)
            if L*gs%l0:
                return False
            if L*gs*(T[e]-T[i0])%k or (4*L*d*d*(l0*l0*B[e]//B[i0]-1))%(B[e]*k):
                return False
    return True


def bases(k):
    nmax=0
    for n in range(3,len(T)):
        if 100*C[n]<=51*k:
            nmax=n
        if T[n]-2>k*k//2:
            break
    if nmax==0:
        return
    for e in range(nmax):
        if k%f.Hn[e] or 1200000*C[e]<=k or 34*C[e]**2>=k*k:
            continue
        step=B[e]
        for n in range(max(3,e+1),nmax+1):
            for q in divs(k):
                if 100*q*C[n]>51*k:
                    break
                if q*step%B[n] or (k//q)%f.Hn[n]:
                    continue
                a=q*q*step//B[n]
                if a*a+1>=a*T[n-e]:
                    break
                if 8*q*q*(T[n]-2)//B[n]>2*k*k or pow(B[n]*(k//q),k.bit_length(),k):
                    continue
                yield n,e,q


@lru_cache(2000)
def static(k,U):
    if U<=0:
        return ()
    return tuple((g,k//(U-k//g)) for g in divs(k)
                 if 4<=g<=2*k//U and U>k//g and k%(U-k//g)==0)


def spectrum(k,n,e,q):
    S=defaultdict(list)
    cap=4*k*k-8*(T[e]-2)//B[e]
    # dictionary keyed by the two residues of one supplementary slot
    for i,b,w,t,h in f.slots(k,e,n):
        if h>cap:
            continue
        for j,J,W,H in S.get(((-M[e]-t)%k,(-M[e]*T[e]-t*T[i])%k),()):
            if h+H>cap or 2*(w+W+C[e])<k:
                continue
            for g,u in static(k,k-w-W-C[e]):
                if final(n,e,q,k,i,b,j,k//J,g,u):
                    yield ((e,k),(j,J),(i,b)),n,q,(g,u)
        S[t%k,(t*T[i])%k].append((i,b,w,h))
        if (M[e]+2*t)%k==0 and (M[e]*T[e]+2*t*T[i])%k==0 and 2*h<=cap:
            for g,u in static(k,k-2*w-C[e]):
                if final(n,e,q,k,i,b,i,k//b,g,u):
                    yield ((e,k),(i,b),(i,b)),n,q,(g,u)


def small(first=2,last=100000):
    for k in range(first,last+1,2):
        pars=defaultdict(list)
        for n,e,q in bases(k):
            pars[e].append((n,q))
        for e,nn in pars.items():
            n=max(n for n,q in nn)
            for P,_,_,fs in spectrum(k,n,e,0):
                m=max(h for h,b in P)
                for n,q in nn:
                    if n<=m:
                        continue
                    _,(i,b),(j,a)=P
                    if final(n,e,q,k,i,b,j,k//a,*fs):
                        yield P,n,q,fs


@lru_cache(None)
def moderate():
    return list(small())


