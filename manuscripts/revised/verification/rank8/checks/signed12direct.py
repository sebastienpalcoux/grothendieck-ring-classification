"""Discriminant 12, two supplementary signed pairs at moderate scale."""
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache


from signed12four import f,T,C,B,M
from signed12middle import final
from signedone import divs


def bases(k):
    nmax=0
    for n in range(3,len(T)):
        if 100*C[n]<=43*k:
            nmax=n
        if T[n]-2>k*k:
            break
    if nmax==0:
        return
    for e in range(nmax):
        if k%f.Hn[e] or 2000*C[e]<=k or 16*3*C[e]**2>=k*k:
            continue
        step=B[e]
        for n in range(max(3,e+1),nmax+1):
            for q in divs(k):
                if 100*q*C[n]>43*k:
                    break
                if q*step%B[n] or (k//q)%f.Hn[n]:
                    continue
                a=q*q*step//B[n]
                if a*a+1>=a*T[n-e]:
                    break
                if 12*q*q*(T[n]-2)//B[n]>2*k*k or pow(B[n]*(k//q),k.bit_length(),k):
                    continue
                yield n,e,q


@lru_cache(2000)
def static(k,U):
    if U<=0:
        return ()
    return tuple((g,k//(U-k//g)) for g in range(4,min(18,2*k//U)+1)
                 if k%g==0 and U>k//g and k%(U-k//g)==0)


def spectrum(k,n,e,q):
    S=defaultdict(list)
    cap=4*k*k-12*(T[e]-2)//B[e]
    # dictionary keyed by the two residues of one supplementary slot
    for i,b,w,t,h in f.slots(k,e,n):
        if 50*w<=k or h>cap:
            continue
        for j,J,W,H in S.get(((-M[e]-t)%k,(-M[e]*T[e]-t*T[i])%k),()):
            if h+H>cap or 8*(w+W+C[e])<5*k:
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


def run():
    S=moderate()
    print("Twelve, up to scale 100000",len(S),"signed spectra")
    assert len(S)==1632


if __name__=="__main__":
    run()
