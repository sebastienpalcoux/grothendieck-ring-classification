"""Exclude every bounded three-denominator prefix at discriminant 33."""
from fractions import Fraction as F
from math import isqrt
from verify_quadratic_73_77 import frame, line_rows, possible, triple_frames

def profiles(prefix=(),left=4,mass=F(0)):
    if not left:
        if F(9,11)<=mass<=F(14,15):
            yield prefix
        return
    assert mass<F(9,11)
    for f in range(prefix[-1] if prefix else 3, 1+int(left/(F(9,11)-mass))):
        new=prefix+(f,)
        if new not in ((3,3,3),(3,3,4),(3,3,5),(3,3,6),(3,4,4)):
            yield from profiles(new,left-1,mass+F(1,f))

def run():
    assert all(33*isqrt((t*t-4)//33)**2!=t*t-4 for t in range(3,46))
    assert 33*F(2,11)**2*(46-2)==46+2
    data=list(profiles())
    assert len(data)==237 and max(p[-1] for p in data)==115
    for p in data:
        if p[:2]==(3,3) and all(z%3 for z in p[2:]):continue
        if p==(3,4,5,7):continue
        if p==(3,6,6,6):
            # A single cubic orbit is excluded by the regular discriminant.
            rows=[(frame.dot(v,v),(),r) for gs,(h,v,r) in triple_frames(6,3)]
        else:rows=line_rows(p)
        s=1-sum(F(1,f) for f in p)
        assert not any(possible(s,Q,33,r) for Q,dims,r in rows),p
    print('All 237 bounded-prefix reciprocal profiles at discriminant 33 are excluded.')

if __name__=='__main__':run()
