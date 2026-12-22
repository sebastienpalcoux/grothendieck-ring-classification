"""One long signed quadratic pair. Exclude conductors (5,12)."""
from fractions import Fraction as F
from itertools import product, combinations_with_replacement
from pathlib import Path
import json
from quarticbounded import Pair
from quarticfarplaces import refine
from quarticlongcuts import Cone
from quarticordinarylarge import quartic

P12=Pair(12,6,1,1,2,4)
short={(8,8): (4,), (8,16): (2,6), (8,24): (2,8), (8,36): (2,12),
       (10,10): (6,), (12,16): (4,4), P12: (2,)}

def first(d,g):
    """Apply conductor divisibility and the dyadic partner test."""
    for v in refine(d,g):
        p,a,ns,G,*_=v
        row=(d,g,*v)
        block=None
        if isinstance(p,Pair):
            if p.n*p.m*p.m%p.g:continue
        elif p[0]!=p[1]:
            J=[i for i,b in enumerate(G) if b.m%4==2]
            if len(J)==2 and sum(F(b.c-1,b.m)for b in G):continue
            if len(J)==1:
                if g==5 or g==12 and 6 not in ns or g==8 and 1 not in ns:continue
                block=[0,int(J[0]==0),int(J[0]==1),1]
        K=Cone(row)
        if block:K.block(block)
        yield row,K

def after(r):
    d,g,p,a,ns,G,*_=r
    # A proper union of the other groups, avoiding the dimension orbit.
    for z in product((0,1),repeat=len(G)+1):
        if not any(z):continue
        K=Cone(r)
        K.block([0,*z])
        yield 'block',K
    if p in [(8,24),(12,16)]:
        assert (sum(p)-2*(G[0].c-G[1].c))%8
        return
    # A bound on s and the quartic supplementary lengths.
    smax={(8,8):F(4,9), (8,16):F(25,48),
          (8,36):F(2,5), P12:F(2,5)}[p]
    K=Cone(r)
    K.ge(K.s,smax)
    yield 'mass',K
    K=Cone(r)
    o=K.ordinary(trans=True)
    K.ge(F(1,30),o[0])
    yield 'quartic',K
    # Use the unrestricted lower bound on each of two quadratic pairs.
    A=[(5,F(1,5)),(12,F(1,3)),(60,F(3,5))]
    for T in combinations_with_replacement(A,2):
        K=Cone(r)
        K.ordinary(T)
        yield 'two pairs',K
    # For one pair the rational lengths are multiples of four.
    # Two fours are impossible from L. At five the first ray fails.
    lo=(0,F(1,8))
    for P in [(5,F(5,9)),*A[1:]]:
        for h in (4,lo):
            K=Cone(r)
            K.ordinary((P,),[h,lo])
            yield 'one pair',K
    if p==(8,36):
        K=Cone(r)
        K.ordinary((),[4,lo,lo,lo])
        yield 'four',K
    if p==(8,16):
        # A rational four: two free coefficients, twice the third
        # on the long pair. Their sum is zero.
        for u,v in product(range(-3,4),repeat=2):
            if (u+v)%2 or 2*(u*u+v*v)+(u+v)**2>24:continue
            K=Cone(r)
            K.ordinary((),[4,lo,lo,lo])
            K.cross([(1,[F(x,4) for x in (2,u,v,-u-v)])])
            yield 'four',K
    if p==(8,8):
        # At (4,8,8,16) the two signed eights are conjugate.
        H=(4,8,8,16)
        def entries(h):
            for c in range(-h,h+1,2):
                if 4+2*c*c+2*(h//2-2-c)**2<=h*h:yield c
        for cs in product(*(entries(h)for h in H)):
            if cs[1]>cs[2] or sum(F(x,h) for x,h in zip(cs,H))!=F(1,2):continue
            xlist=range(-4,5,2) if cs in ((0,0,2,4),(0,2,2,0)) else (None,)
            for x in xlist:
                if cs==(0,2,2,0) and x==2:continue
                K=Cone(r)
                K.eq(K.s,F(7,16))
                K.cross([(1,[F(2,h),F(2*c,h),1-F(4+2*c,h)])for c,h in zip(cs,H)])
                if x is not None:K.eq(K.A[1][1],F(x,2))
                yield 'last',K

def problems():
    assert not list(quartic((5,12,60),30))
    seen=set()
    for r,K in first(5,12):
        p,G=r[2],r[5]
        if short.get(p)!=tuple(i.c for i in G) or any(b.y for b in G):
            yield 'signed',K
            continue
        assert p not in seen
        seen.add(p)
        if p!=(10,10):yield from after(r)
    assert seen==set(short)

def run():
    if not __debug__:raise SystemExit('Enable assertions')
    data=json.loads(Path(__file__).with_suffix('.json').read_text())
    counts={}
    for (name,K),c in zip(problems(),data,strict=True):
        assert K.verify(c)
        counts[name]=counts.get(name,0)+1
    print('Long pair at twelve, supporting inequalities',len(data),sorted(counts.items()))

if __name__=='__main__':run()
