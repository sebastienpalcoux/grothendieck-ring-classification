"""Quadratic dimension of conductor eight, long signed pair at five."""
from quarticlong60 import first, quartic, product, combinations_with_replacement
from quarticlongcuts import Cone, Pair, F
from pathlib import Path
import json

U=Pair(8,2,2,1,4,8)
V=Pair(5,5,2,4,16,8)
short={(4,16):((0,0),(6,0)),(4,20):((0,0),(8,0)),(6,6):((2,0),),
       (8,8):((4,0),),(8,32):((2,0),(8,0)),(9,16):((1,0),(6,0)),
       (10,10):((6,0),),(12,12):((6,0),),U:((4,0),),V:((4,0),),
       V._replace(m=6):((4,0),),V._replace(m=10):((6,-2),)}
axes=((5,F(1,5)),(8,F(1,2)),(40,F(9,10)))
lo=(0,F(1,8))

def rest(r):
    p,G=r[2],r[5]
    for z in product((0,1),repeat=len(G)+1):
        if not any(z):continue
        if p==(9,16) and z==(1,0,0):continue
        if p in ((8,8),U) and z==(0,1):continue
        K=Cone(r)
        K.block([0,*z])
        yield 'blocks',K
    if p in (V._replace(m=6),V._replace(m=10)):return
    K=Cone(r)
    K.ge(K.s,F(9,16))
    yield 'mass',K
    K=Cone(r)
    o=K.ordinary(trans=True)
    K.ge(F(1,30),o[0])
    yield 'quartic',K
    for T in combinations_with_replacement(axes,2):
        K=Cone(r)
        K.ordinary(T)
        yield 'two pairs',K
    # One quadratic pair. Rational lengths have valuation >= 2
    # apart from the isolated nine, or a separate block on F.
    for a,b in axes:
        if a==5 and p not in ((9,16),):b=F(5,9)
        for w in ([4,9],[9,lo]) if p==(9,16) else ([4,lo],[lo,lo]):
            K=Cone(r)
            K.ordinary([(a,b)],w,isolated=9)
            yield 'one pair',K
    for w in ([4,9,lo,lo],[9,lo,lo,lo]) if p==(9,16) else ([4,lo,lo,lo],[lo]*4):
        if p==(8,8) and w[0]!=4:continue
        K=Cone(r)
        K.ordinary([],w,isolated=9)
        yield 'rational',K
    if p not in ((8,8),U):return
    # F is a separate block or two separate singletons.
    def new():
        K=Cone(r)
        K.block([0,0,1])
        K.cross([(2,K.A[-1])])
        return K
    for z in axes:
        for w in ([4,lo],[lo,lo]):
            K=new()
            o=K.ordinary([z],w)
            K.eq(o[0],K.af)
            yield 'separate pair',K
        K=new()
        o=K.ordinary([z],[4,lo])
        K.eq(o[1]+o[2],K.af)
        yield 'separate four',K
    K=new()
    K.ordinary([],[4,lo,lo,lo])
    yield 'separate rational',K

def problems():
    assert not list(quartic((5,8,40),30))
    seen=set()
    for r,K in first(8,5):
        p=r[2]
        c=tuple((b.c,b.y)for b in r[5])
        if p==U._replace(m=10) and c in (((6,0),),((6,8),)):
            seen.add((p,c))
            continue
        if short.get(p)!=c:
            yield 'signed',K
            continue
        assert p not in seen
        seen.add(p)
        if p not in ((6,6),(10,10)):yield from rest(r)
    assert len(seen)==14 and set(short)<=seen

def run():
    if not __debug__:raise SystemExit('Enable assertions')
    data=json.loads(Path(__file__).with_suffix('.json').read_text())
    counts={}
    for (name,K),c in zip(problems(),data,strict=True):
        assert K.verify(c)
        counts[name]=counts.get(name,0)+1
    print('Long pair at five, supporting inequalities',len(data),sorted(counts.items()))

if __name__=='__main__':run()
