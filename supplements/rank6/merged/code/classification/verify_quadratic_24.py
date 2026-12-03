"""Exact complementary profiles at quadratic fundamental discriminant 24."""
from fractions import Fraction as F
from verify_quadratic_33_short import frame, line_rows, possible, triple_frames
from verify_quadratic_57_69 import large_frames


def remaining(prefix=(),left=4,mass=F(0)):
    lower=F(794,1000)
    if not left:
        if lower<=mass<=F(14,15):
            yield prefix
        return
    assert mass<lower
    for f in range(prefix[-1] if prefix else 3,1+int(left/(lower-mass))):
        extended=prefix+(f,)
        if extended not in ((3,3,3),(3,3,4),(3,3,5),(3,3,6),(3,3,7),(3,4,4)):
            yield from remaining(extended,left-1,mass+F(1,f))


def run():
    data=list(remaining())
    assert len(data)==709
    assert (F(206,1000)-F(2,1650))**2>F(1,24)
    hits=set()
    for p in data:
        s=1-sum(F(1,f) for f in p)
        if (s-F(2,1650))**2>F(1,24):
            continue
        if p in ((3,4,5,7),(5,5,5,5)) or (p[:2]==(3,3) and p[2]%3):
            continue
        if p==(3,6,6,6):
            rows=[(frame.dot(v,v),(),r) for gs,(h,v,r) in triple_frames(6,3)]
        else:
            rows=line_rows(p)
        for Q, dims, r in rows:
            if possible(s,Q,24,r):
                hits.add((p,Q,dims,r))
    assert hits=={((4,4,4,8),1,(1,1,1,1,2),F(0))}
    eps=F(2,1650)
    assert F(2,5)*(F(1,3)-eps)**2>F(1,24)
    s150=F(1,6)-F(1,150)
    assert (s150-eps)**2+F(2,3)*s150**2>F(1,24)
    Ns={6*b*b for b in range(1,8) if b%3 and 6<6*b*b<=312}
    assert Ns=={24,96,150,294}
    assert Ns|{8}=={8,24,96,150,294}
    for N,rows in large_frames(294,(3,4,4),True).items():
        if N in Ns|{8}:
            assert not any(possible(F(1,6)-F(1,N),q,24,r) for q,d,r,*rest in rows)
    print('709 bounded profiles and five final fourth denominators verified at discriminant 24.')


if __name__=='__main__':
    run()
