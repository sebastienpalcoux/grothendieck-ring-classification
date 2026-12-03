"""Bounded-denominator and exact census checks at quadratic discriminant eight."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import prod
from verify_quadratic_unit_orbits import admissible_parities

from verify_quadratic_17 import squarefree_part
from verify_quadratic_33_short import frame, line_rows, possible, triple_frames


def profiles(prefix=(), left=4, mass=F(0)):
    lower=F(645,1000)
    if not left:
        if lower<=mass<=F(14,15):
            yield prefix
        return
    assert mass<lower
    for f in range(prefix[-1] if prefix else 4,1+int(left/(lower-mass))):
        p=prefix+(f,)
        if p in ((4,4,4),(4,4,5),(4,4,6),(4,5,5)):
            continue
        yield from profiles(p,left-1,mass+F(1,f))


def regular_allowed(profile):
    fields=[]
    for f,m in Counter(profile).items():
        fields.append({1} if m==1 else {1}|{
            abs(d) for d in range(-2*f,2*f+1)
            if d and (2*f)%abs(d)==0 and frame.fundamental(d)})
    return any(squarefree_part(prod(profile)*e)==squarefree_part(8*prod(ds))
               for e in (1,2) for ds in product(*fields))


def run():
    data=set(profiles())|{(4,4,5,5),(4,4,6,6),(4,5,5,5)}
    short={(3,4,6,12),(3,6,6,6),(3,4,4,12)}
    short.update(tuple(sorted((3,f,g,n))) for f,g in ((9,9),(12,6),(15,5),(24,4))
                 for n in range(6,49,3))
    assert len(data)==664 and len(short)==63
    assert (F(355,1000)-F(2,1650))**2>F(1,8)
    hits=set()
    for p in sorted(data|short):
        s=1-sum(F(1,f) for f in p)
        if s<F(1,15) or (s-F(2,1650))**2>F(1,8) or not regular_allowed(p):
            continue
        if len(set(p))==1:
            assert p[0] in (5,6)
            continue
        multiplicities=Counter(p)
        if max(multiplicities.values())==3:
            (f,m),(g,n)=multiplicities.most_common()
            assert f in (4,5,6) or (f,g) in ((7,4),(9,3))
            rows=[(frame.dot(v,v),tuple(sorted(int(x) for x,y in zip(h,v) if not y)),r)
                  for _,(h,v,r) in triple_frames(f,g)]
        else:
            rows=line_rows(p)
        for Q,d,r in rows:
            if d.count(1)!=3 and possible(s,Q,8,r) and admissible_parities(s,Q,r,6):
                hits.add((p,Q,d,r))
    expected={
        ((4,4,7,56),133,(1,1),r) for r in (F(36,361),F(325,361))}
    expected|={((4,7,7,8),133,(1,),r) for r in (F(36,361),F(325,361))}
    expected|={((4,4,8,25),67,(1,1),r) for r in (F(199,4489),F(4290,4489))}
    expected.add(((4,4,8,8),2,(1,1,1,1),F(0)))
    assert hits==expected
    shapes=[(h,v) for _,(h,v,r) in frame.search((4,4,8,25))[1]
            if frame.dot(v,v)==67 and r in (F(199,4489),F(4290,4489))]
    assert shapes and all(sum(v)==11 and sum(abs(x) for x,y in zip(h,v) if y)==F(76,67)
                          for h,v in shapes)
    print('727 reciprocal profiles and four surviving unit-orbit profiles checked at discriminant eight.')


if __name__=='__main__':
    run()
