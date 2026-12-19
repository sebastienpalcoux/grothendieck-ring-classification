"""The lower bounds .060 and .065 on the ordinary energy at eight."""
from silvertwopos import stat,mass
from fractions import Fraction as Q
from silvertwoordinary import candidates,spectrum
from fourblocks import allowed
from silverdata import primitive


def small(F,r):
    # With at most one four. Explicit reservations >=12, rest >=8.
    N=8-r*2-F
    for c in range(N//2+1):
        for g in stat(1-Q(F,4)-Q(c,6)-(Q(255,1000) if r==1 else Q(442,1000)),N-c):
            if sum(a>=12 and a%3==0 for a in g)<c:continue
            G=(4,)*F+(6,)*c+g
            x=1-mass(G)
            for b in ((0,) if r==1 else range(2,9)):
                s=x-(Q(1,b) if b else 0)
                if s<=0 or Q(9998,10000)*s*s+(Q(1,2*b*b)if b else 0)>=Q(65,1000):continue
                yield s,G,b

def more():
    # K-notation in the loop is the denominator power of two, i.e. 2^(K_0-1).
    for g in stat(Q(1,2)-Q(255,1000),4):
        if any(a%4 for a in g):continue
        s=Q(1,2)-mass(g)
        if s<=0 or s.denominator%4:continue
        K=s.denominator&-s.denominator
        if K<8 or K==8 and s>=Q(245,1000):continue
        if sum((a&-a)==2*K for a in g)<2 or any((a&-a)>2*K for a in g):continue
        yield s,(4,4)+g,0


def columns():
    W=set()
    for h,x,y,d in allowed():
        if h[2]!=h[3] or x[0]%2:continue
        if min(h.count(i)for i in set(h))==1:continue
        assert h[2]==0 and max(h)==1
        W.add((h.count(0),x[0],x[1],y[1],tuple(sorted(zip(h[4:],x[4:],y[4:])))))
    return sorted(W)


def run():
    L=[sorted(small(i,j))for i in [0,1]for j in [1,2]]+[sorted(more())]
    print("Eight, low energy, two ordinary fours",columns())
    G=sorted(set(p for V in L for p in V))
    assert min(primitive(n)for n in range(121,161))>2000*3400
    A=sorted(set(z[:4]for z in candidates(G)))
    print("  lists, max numerator, prescribed scales",list(map(len,L)),max(s.numerator for s,g,a in G),len(A))
    W=[p for n,e,q,k in A for p in spectrum(k,n,e,q)]
    print("  signed spectra",W)
    assert all(min(p[0][1][1],p[0][2][1])<=5000 for p in W)


if __name__=='__main__':
    run()
