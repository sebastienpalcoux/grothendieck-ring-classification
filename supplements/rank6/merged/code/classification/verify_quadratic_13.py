"""All-height quadratic-discriminant-thirteen profile and frame checks."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import prod
from verify_quadratic_17 import squarefree_part
from verify_quadratic_33_short import frame, line_rows, possible, triple_frames


def profiles(prefix=(), left=4, mass=F(0)):
    lower=F(721,1000)
    if not left:
        if lower<=mass<=F(14,15):
            yield prefix
        return
    assert mass<lower
    for f in range(prefix[-1] if prefix else 3,1+int(left/(lower-mass))):
        p=prefix+(f,)
        if len(p)==3 and p[:2]==(3,3) and (p[2]%3 or p[2]<=18):
            continue
        if p in ((3,4,4),(3,4,5),(3,4,6),(3,4,7),(3,5,5),(4,4,4)):
            continue
        yield from profiles(p,left-1,mass+F(1,f))


def regular_allowed(profile):
    fields=[]
    for f,m in Counter(profile).items():
        fields.append({1} if m==1 else {1}|{
            abs(d) for d in range(-2*f,2*f+1)
            if d and (2*f)%abs(d)==0 and frame.fundamental(d)})
    return any(squarefree_part(prod(profile)*e)==squarefree_part(13*prod(ds))
               for e in (1,13) for ds in product(*fields))


def two_threes():
    solutions=[]
    for t,k,l,m,n in product(range(-2,3),repeat=5):
        a,b=1-t-k-l,1-t-m-n
        if (a+k)%3 or (t+m)%3:
            continue
        v,w=(1,1,a,t,k,l),(1,1,t,b,m,n)
        H,J,d=frame.dot(v,v),frame.dot(w,w),frame.dot(v,w)
        for x,y,z in ((9-H,9-J,-d),(9+3*a-2*H,9+3*b-2*J,3*t-2*d),
                      (9-3*a,9-3*b,-3*t)):
            if min(x,y)<0 or x*y<z*z:
                break
        else:
            solutions.append((v,w))
    assert solutions==[((1,1,0,0,0,1),(1,1,0,1,0,0))]


def run():
    data=list(profiles())+[(3,3,b,b) for b in (9,12,15,18)]+[(3,4,6,6),(3,5,5,5)]
    assert len(data)==len(set(data))==578
    assert (F(279,1000)-F(2,1650))**2>F(1,13)
    hits=set()
    for p in data:
        s=1-sum(F(1,f) for f in p)
        if (s-F(2,1650))**2>F(1,13) or not regular_allowed(p) or p==(5,5,5,5):
            continue
        multiplicities=Counter(p)
        if max(multiplicities.values())==3:
            (f,m),(g,n)=multiplicities.most_common()
            assert f in (4,5), p
            rows=[(frame.dot(v,v),tuple(sorted(int(x) for x,y in zip(h,v) if not y)),r)
                  for _,(h,v,r) in triple_frames(f,g)]
        else:
            rows=line_rows(p)
        for Q,d,r in rows:
            if d.count(1)!=3 and possible(s,Q,13,r):
                hits.add((p,Q,r))
    assert hits=={
        ((3,4,12,16),39,F(74,169)),((3,4,12,16),39,F(95,169)),
        ((4,4,5,45),10,F(4,25)),((4,4,6,6),6,0),((4,4,8,8),4,0),
        ((4,4,9,9),10,F(4,25)),((4,4,9,9),90,F(2,25))}
    for p,Q,shape in (
        ((4,4,6,6),6,[(1,0),(1,0),(2,0),(0,2),(0,1),(0,1)]),
        ((4,4,8,8),4,[(1,0),(1,0),(1,1),(-1,1),(0,1),(0,1)])):
        kept=[(h,v) for _,(h,v,r) in frame.search(p)[1] if frame.dot(v,v)==Q and not r]
        assert kept and all(sorted(zip(h,v))==sorted(shape) for h,v in kept)
    assert all((13*w*w-20)%25 for w in range(25))
    assert all((13*w*w-4)%5 for w in range(5))
    two_threes()
    print('578 reciprocal profiles, five remaining profiles, two exact deformation rows, and the two-three-row restrictions verified at 13.')


if __name__=='__main__':
    run()
