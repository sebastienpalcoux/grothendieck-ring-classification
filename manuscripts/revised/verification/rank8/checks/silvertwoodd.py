"""Odd lengths and low valuation at discriminant eight."""
from silvertwopos import stat,mass
from fractions import Fraction as Q
from fourblocks import allowed
from silvertwoordinary import candidates,spectrum
from silverdata import primitive

def small(O,F,r,h=0,short=False):
    # exactly F fours, r moving pairs, odd position h if positive
    N=8-r*2-F-int(h>0)
    U=1-Q(F,4)-(Q(1,h) if h else 0)
    L=Q(9,40) if O==50 and r==1 else Q(39,100) if O==50 else Q(246,1000) if O==61 and r==1 else Q(428,1000) if O==61 else Q(294,1000) if r==1 else Q(509,1000)
    for c in range(N//2+1):
        for g in stat(U-Q(c,6)-L,N-c):
            if short and any(a%8==0 for a in g):continue
            if sum(a>=12 and a%3==0 for a in g)<c:continue
            G=(4,)*F+((h,)if h else ())+(6,)*c+g
            x=1-mass(G)
            for b in ((0,) if r==1 else range(2,11)):
                s=x-(Q(1,b) if b else 0)
                if s<=0 or Q(9998,10000)*s*s+(Q(1,2*b*b)if b else 0)>=Q(O,1000):continue
                yield s,G,b


def oddcols():
    W=set()
    for h,x,y,d in allowed():
        if h[2]!=h[3] or sum(h.count(i)==1 for i in set(h))!=1:continue
        assert max(h)==2 and h[2]==0 and h.count(2)==1
        if x[0]%2==0:
            W.add(tuple(sorted(zip(h[4:],x[4:],y[4:]))))
    return W


def run():
    print("Eight, an odd length with two fours and even diagonal",sorted(oddcols()))
    L=[sorted(set(p for F in range(2) for r in (1,2) for p in small(61,F,r,h))) for h in (7,9)]
    L.append(sorted(set(p for r in (1,2)for p in small(86,0,r,0,True))))
    L.append(sorted(set(p for r in (1,2)for p in small(50,1,r,0,True))))
    V=sorted(set(p for v in L for p in v))
    assert min(primitive(n)for n in range(121,209))>2000*31000
    A=sorted(set(z[:4]for z in candidates(V)))
    print("  lists, max numerator, prescribed scales",list(map(len,L)),max(s.numerator for s,g,a in V),len(A))
    assert not any(list(spectrum(k,n,e,q))for n,e,q,k in A)


if __name__=='__main__':
    run()