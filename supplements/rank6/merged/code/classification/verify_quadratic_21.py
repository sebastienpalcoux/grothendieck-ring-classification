"""Replay of the bounded complementary frames and the two escaped prefixes at 21."""
from fractions import Fraction as F
from math import isqrt
from verify_quadratic_33_short import frame,line_rows,possible,triple_frames
from verify_quadratic_57_69 import large_frames


def profiles(prefix=(),left=4,mass=F(0)):
    lower=F(39,50)
    if not left:
        if lower<=mass<=F(14,15):
            yield prefix
        return
    assert mass<lower
    for f in range(prefix[-1] if prefix else 3,1+int(left/(lower-mass))):
        p=prefix+(f,)
        if p not in ((3,3,3),(3,3,4),(3,3,5),(3,3,6),(3,3,7),(3,3,8),(3,4,4),(3,4,5)):
            yield from profiles(p,left-1,mass+F(1,f))


def add_hits(p,rows,hits):
    s=1-sum(F(1,f) for f in p)
    if (s-F(2,1650))**2<=F(1,21):
        for Q,d,r in rows:
            if possible(s,Q,21,r):
                hits.add((p,Q,d,r))


def squareclass(n,f):
    return f*isqrt(n//f)**2==n


def signed_fractions(X):
    """All pairs of reciprocal multiples of 3 attaining the given positive X."""
    sols=set()
    for a in range(3,1+int(2/X),3):
        b=X-F(1,a)
        if b and abs(b.numerator)==1 and b.denominator%3==0:
            sols.add((a,b))
    return sols


def run():
    data=list(profiles())+[(3,3,5,15)]
    assert len(data)==730 and (F(11,50)-F(2,1650))**2>F(1,21)
    hits=set()
    for p in data:
        if p==(5,5,5,5) or (p[:2]==(3,3) and p[2]%3 and p!=(3,3,5,15)):
            continue
        if p[:3]==(3,3,9) and p[3]!=9:
            continue
        if p==(3,6,6,6):
            rows=[(frame.dot(v,v),(),r) for gs,(h,v,r) in triple_frames(6,3)]
        else:
            rows=line_rows(p)
        add_hits(p,rows,hits)
    assert {(p,Q) for p,Q,d,r in hits}=={
        ((3,4,7,7),11),((3,4,7,16),71),((4,4,4,12),2),
        ((4,4,4,17),13),((4,4,4,21),17)}
    assert all(d.count(1)==4 for p,Q,d,r in hits if p[0]==4)
    for _,(h,v,r) in triple_frames(4,12):
        if frame.dot(v,v)==2:
            assert len({x for x,y in zip(h,v) if y})==2
    eps=F(2,1650)
    for s in [F(11,84),F(71,336),F(1,6)-F(1,28),F(1,6)-F(1,169)]:
        X=F(1,3)-s
        assert (s-eps)**2+(1-F(4,X.numerator**2))*X**2>F(1,21)
        q=F(1,2)-s
        assert q.numerator!=1 or q.denominator%3!=0
        assert not signed_fractions(X)
    assert (F(1,6)-F(1,180)-eps)**2+F(8,9*36)>F(1,21)
    pool={n for n in range(7,180) if n%3 and (squareclass(n,1) or squareclass(n,7))}
    actual=set()
    for n,rows in large_frames(179,(3,4,4),True).items():
        if n in pool:
            for Q,d,r,*_ in rows:
                if possible(F(1,6)-F(1,n),Q,21,r):
                    actual.add(n)
    assert actual=={28,169}
    assert (F(13,60)-F(1,160)-eps)**2+F(3,7)*F(7,60)**2>F(1,21)
    for a in (3,6,9,12,15):
        for b in range(3,180,3):
            for e in (1,-1):
                z=F(1,a)+e*F(1,b)-F(7,60)
                if z>0 and z.numerator==1 and z.denominator>=160:
                    n=z.denominator
                    assert n%3==0 or not(squareclass(n,5) or squareclass(n,35))
    pool={n for n in range(6,160) if n%3 and (squareclass(n,5) or squareclass(n,35))}
    assert pool=={20,35,80,125,140}
    for n in pool:
        p=(3,4,5,n)
        last=set()
        add_hits(p,line_rows(p),last)
        assert not last
    print('730 bounded profiles and both escaped prefixes checked at discriminant 21.')


if __name__=='__main__':
    run()
