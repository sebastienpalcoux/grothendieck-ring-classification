"""Bounded-prefix and final common-support arithmetic checks in Q(sqrt(7))."""
from fractions import Fraction as F
from verify_quadratic_33_short import line_rows, possible, frame, triple_frames
from verify_quadratic_57_69 import large_frames

def profiles(prefix=(),left=4,mass=F(0)):
    if not left:
        if F(809,1000)<=mass<=F(14,15):
            yield prefix
        return
    assert mass<F(809,1000)
    for f in range(prefix[-1] if prefix else 3,1+int(left/(F(809,1000)-mass))):
        new=prefix+(f,)
        if (len(new)==3 and new[:2]==(3,3) and new[2]%3) or new in ((3,3,3),(3,3,6),(3,4,4)):
            continue
        yield from profiles(new,left-1,mass+F(1,f))

def run():
    for limit in (F(191,1000),F(4,21)):
        assert limit-2*F(1,1650)>0 and (limit-2*F(1,1650))**2>F(1,28)
    data=list(profiles())
    assert len(data)==116 and max(p[-1] for p in data)==38
    hits=set()
    for p in data:
        if p==(3,4,5,7):continue
        if p==(3,6,6,6):
            rows=[(frame.dot(v,v),(),r) for gs,(h,v,r) in triple_frames(6,3)]
        else:rows=line_rows(p)
        s=1-sum(F(1,f) for f in p)
        for Q,dims,r in rows:
            if possible(s,Q,28,r):hits.add((p,Q,r))
    assert hits=={((3,4,7,12),48,F(7,64))}
    endpoints={m*z*z for m in (21,42) for z in range(1,6) if not z%3==0 and m*z*z<=312}
    assert endpoints=={21,42,84,168}
    for N,rows in large_frames(max(endpoints),(3,4,4)).items():
        if N in endpoints:
            s=F(1,6)-F(1,N)
            assert not any(possible(s,Q,28,r) for Q,dims,r in rows)
    print('116 finite profiles and four endpoint denominator tests verified.')

if __name__=='__main__':run()
