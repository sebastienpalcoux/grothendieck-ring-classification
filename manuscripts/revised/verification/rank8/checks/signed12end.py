"""Discriminant 12. The last two supplementary signed pairs."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import permutations

from signed12direct import moderate
from signed12four import C,M,T,f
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


def integral_at_two(mass):
    """A reduced rational is 2-adically integral exactly when its denominator is odd."""
    return mass.denominator%2==1


@lru_cache(None)
def blocks(P,fs,ordinary):
    # (size, reciprocal mass, number of fours, number of sixes)
    A=[(2,Q(C[i],b),0,0) for i,b in P]+[(1,Q(1,g),g==4,g==6) for g in fs]
    d=set()
    for z in parts(tuple(range(len(A)))):
        S=[]
        for row in z:
            t,w,l,h=map(sum,zip(*(A[i] for i in row)))
            if not integral_at_two(w) or (ordinary and l>1) or (h and l):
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


def conductor_profile(P,static):
    # One entry per K-factor and per rational factor. At a repeated
    # supplementary pair this is the split option, see the quartic
    # argument in the proof for the other option.
    def v2(k):
        return (k & -k).bit_length()-1
    return (tuple(2*v2(b)+i%2-2 for i,b in P)
            +tuple(v2(f) for f in static))


def run():
    # Two sixes together contribute 1/3, one alone contributes 1/6.
    assert blocks((),(6,6),False)=={((2,Q(1,3),0,2),)}
    assert not blocks((),(4,4),False)
    initial=moderate()
    L=[(p,y) for p in initial for y in f.ordinary(*p)]
    A=[(p,y) for p,y in L if quick(p,y)]
    V=[(p,y) for p,y in A if dyad(p,y)]
    S=sorted({(P[0][1],n,q,P[0][0],tuple(sorted(P[1:])),fs)
              for (P,n,q,fs),y in V})
    assert (len(initial),len(L),len(A),len(V))==(1632,299,204,27)
    assert S==[(48,4,1,0,((2,12),(2,12)),(6,8)),
               (240,6,1,4,((1,10),(4,30)),(4,8)),
               (912,8,1,0,((2,12),(5,38)),(4,8))]
    profiles=[conductor_profile(((e,k),)+supp,fs) for k,n,q,e,supp,fs in S]
    assert all(p.count(1)==1 for p in profiles)
    print("Twelve, ordinary join, quick, blocks, distinct signed",len(L),len(A),len(V),len(S))
    print("  k, n, q, e, supplementary pairs and static rows",S)
    print("  dyadic conductor exponents for quadratic moving factors",profiles)
