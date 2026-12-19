"""Eliminating the signed three-pair spectra through multiplier 100000."""
from silverdata import f
from silvertwodirect import moderate
from silvertwojoin import dyad,fast,quick,ready,blocks
from silvertwoxz import xvalues,comb


def step(G,F):
    A=[]
    for p,W in G:
        V=[r for r in W if F(p,r)]
        if V:
            A.append((p,V))
    print("  ",F.__name__,len(A),sum(len(R) for p,R in A))
    return A


def last(p,L):
    P,n,q,fs=p
    (e,k),(i,b),(j,g)=P
    R=set(r for Z,X,Y in L for r in Y)
    print("  ",P,n,fs,len(R))
    assert q==1
    for W,ss in R:
        single=all(len(B)==1 for B in blocks(P,fs,False) if B in blocks(W,ss,True))
        if k==56:
            assert ss.count(14)==1 and set(ss)<={4,8,14}
            assert all(m==1 and a==8 for m,a in W[1:])
        elif k==672:
            assert W==((6,672),) and ss==(6,6,6,6,28,336) and fs==(14,14)
        elif k==96:
            assert single and fs==(4,4)
            assert all(Z[-1]==((2,0),(0,0)) for Z,X,Y in L)
        elif k==112:
            assert single and n==4 and ss[0]==4
            assert (W[1:],ss) in ((((1,28),(1,8)),(4,8)),
                                   (((1,28),),(4,8,8,8)),
                                   (((2,56),(2,28)),(4,8)))
        else:
            assert k==168 and P==((3,168),(1,24),(3,28))
            assert fs==(4,4) and all(Z[-1]==((2,0),(0,0)) for Z,X,Y in L)


def run():
    S=moderate()
    print("Eight, three signed pairs, multiplier through 100000",len(S))
    G=[(p,R)for p in S if (R:=list(f.ordinary(*p)))]
    print("  with ordinary data",len(G),sum(len(R)for p,R in G))
    for F in (quick,dyad,fast,ready):
        G=step(G,F)
    A=[(p,R,X) for p,R in G if (X:=list(xvalues(p)))]
    print("  X tests, remaining spectra and choices",len(A),sum(len(X)for p,R,X in A))
    L=[(p,V) for p,R,X in A if (V:=list(comb(p,R,X)))]
    print("  with indicators",len(L))
    for p,V in L:
        last(p,V)


if __name__=="__main__":
    run()
