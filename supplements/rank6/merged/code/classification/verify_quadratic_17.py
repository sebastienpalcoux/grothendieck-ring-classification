"""Bounded character frames and local arithmetic at quadratic discriminant 17."""
from fractions import Fraction as F
from collections import Counter
from itertools import product
from math import isqrt,prod
from verify_quadratic_33_short import frame,line_rows,possible,triple_frames


def squarefree_part(n):
    for k in range(2,isqrt(n)+1):
        while n%(k*k)==0:
            n//=k*k
    return n


def regular_allowed(profile):
    fields=[]
    for f,m in Counter(profile).items():
        if m==1:
            fields.append((1,))
        else:
            fields.append({1}|{abs(d) for d in range(-2*f,2*f+1)
                               if d and (2*f)%abs(d)==0 and frame.fundamental(d)})
    return any(squarefree_part(prod(profile)*e)==squarefree_part(17*prod(ds))
               for e in (1,17) for ds in product(*fields))


def profiles(prefix=(),left=4,mass=F(0)):
    lower=F(756,1000)
    if not left:
        if lower<=mass<=F(14,15):
            yield prefix
        return
    assert mass<lower
    for f in range(prefix[-1] if prefix else 3,1+int(left/(lower-mass))):
        p=prefix+(f,)
        if p in ((3,3,3),(3,3,4),(3,3,6),(3,4,4),(3,4,5)):
            continue
        if len(p)==3 and p[:2]==(3,3) and (p[2]%3 or p[2]==9):
            continue
        yield from profiles(p,left-1,mass+F(1,f))


def run():
    data=list(profiles())+[(3,3,9,9)]
    assert len(data)==677 and (F(244,1000)-F(2,1650))**2>F(1,17)
    hits=set()
    for p in data:
        s=1-sum(F(1,f) for f in p)
        if (s-F(2,1650))**2>F(1,17) or not regular_allowed(p) or p==(5,5,5,5):
            continue
        multiplicities=Counter(p)
        if max(multiplicities.values())==3:
            (f,m),(g,n)=multiplicities.most_common()
            assert f in (4,5,6,7)
            rows=[(frame.dot(v,v),tuple(sorted(int(x) for x,y in zip(h,v) if not y)),r)
                  for _,(h,v,r) in triple_frames(f,g)]
        else:
            rows=line_rows(p)
        for Q,d,r in rows:
            if d.count(1)!=3 and possible(s,Q,17,r):
                hits.add((p,Q,d,r))
    assert hits=={((4,4,4,17),13,(1,1,1,1),r) for r in (F(51,169),F(118,169))}
    assert not any((17*w*w-4)%5==0 for w in range(5))
    assert not any((17*w*w-20)%25==0 for w in range(25))
    print('677 bounded profiles, projector norm at four equal codegrees, and local discriminant checks passed at 17.')


if __name__=='__main__':
    run()
