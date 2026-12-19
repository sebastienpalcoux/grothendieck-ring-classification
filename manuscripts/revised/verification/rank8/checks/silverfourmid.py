"""Second step in the signed four-pair bound at eight."""
from fractions import Fraction as Q
from math import lcm

from silverdata import f,T,C,B,M,root
from silverfourlow import one,two


def labels():
    t=Q(1,2000)
    H=4*(3*t+root(7*t))
    assert not list(one(t,H))
    A=set()
    for (i,b,h,c),y,*_ in two(t,H):
        assert y>=Q(1,4)
        A.add(((i,b,h,c),y.numerator,y.denominator,lcm(b,c),None,max(i,h)))
    return sorted(A)


def signed(L):
    for (i,b,h,c),n,e,j,q,l,k in f.two_free(L,100000,51):
        if k<2000*C[e] or max(i,j,h)==1:
            continue
        P=((e,k),(i,b),(h,c),(j,k//l))
        if any((k//w)*B[e]%B[a] for a,w in P):
            continue
        if any(sum((k//w)*M[a]*T[a]**u for a,w in P)%k for u in (0,1,2,3)):
            continue
        if 16*q*q*(T[n]-2)//B[n]+sum(8*(k//w)**2*(T[a]-2)//B[a] for a,w in P)>4*k*k:
            continue
        yield P,n,q


def run():
    L=labels()
    print("Eight, four pairs, t at most 1/2000. Short pairs, scale lcm",len(L),max(z[3] for z in L))
    S=list(signed(L))
    print("  signed spectra",len(S))
    A=[(p,v) for p in S for v in f.ordinary(*p)]
    print("  with ordinary",len(A))
    assert not A


if __name__=="__main__":
    run()
