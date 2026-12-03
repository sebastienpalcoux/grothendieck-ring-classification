"""Bounded-denominator and exact census checks at quadratic discriminant 12."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import prod
from pathlib import Path
import json

from verify_quadratic_17 import squarefree_part
from verify_quadratic_33_short import frame, line_rows, possible, triple_frames


def profiles(prefix=(), left=4, mass=F(0)):
    lower=F(71,100)
    if not left:
        if lower<=mass<=F(14,15):
            yield prefix
        return
    assert mass<lower
    for f in range(prefix[-1] if prefix else 3,1+int(left/(lower-mass))):
        p=prefix+(f,)
        if p in ((3,3),(3,4,4),(3,4,5),(3,4,6),(3,4,7),(3,5,5),(4,4,4)):
            continue
        yield from profiles(p,left-1,mass+F(1,f))


def regular_allowed(profile):
    fields=[]
    for f,m in Counter(profile).items():
        fields.append({1} if m==1 else {1}|{
            abs(d) for d in range(-2*f,2*f+1)
            if d and (2*f)%abs(d)==0 and frame.fundamental(d)})
    return any(squarefree_part(prod(profile)*e)==squarefree_part(12*prod(ds))
               for e in (1,6) for ds in product(*fields))


def census():
    import sympy as sp
    t=sp.Symbol('t')
    data=json.loads((Path(__file__).resolve().parents[1]/'rank6_atlas_crosswalk.json').read_text())
    got=Counter()
    for ring in data['modeled']:
        mats=list(map(sp.Matrix,ring['N']))
        pol=sum((m*m.T for m in mats),sp.zeros(6)).charpoly(t).as_poly()
        roots=[(interval,factor) for factor,_ in pol.factor_list()[1]
               for interval,_ in factor.intervals(eps=sp.Rational(1,100000))]
        interval,fac=max(roots,key=lambda pair:pair[0])
        assert all(other[1]<interval[0] for other,_ in roots if other!=interval)
        if fac.degree()==2 and sp.sqrt(fac.discriminant()/12).is_Rational:
            got[(-int(fac.nth(1)),int(fac.nth(0)),max(map(max,mats)))]+=1
    assert got==Counter({(24,96,2):4,(48,144,1):1,(48,144,2):2,(96,576,4):1,(216,864,6):1})


def run():
    data=list(profiles())+[(3,4,6,6),(3,4,7,7),(3,5,5,5)]
    assert len(data)==len(set(data))==1059 and (F(29,100)-F(2,1650))**2>F(1,12)
    hits=set()
    for p in data:
        s=1-sum(F(1,f) for f in p)
        if (s-F(2,1650))**2>F(1,12) or not regular_allowed(p) or p==(5,5,5,5):
            continue
        multiplicities=Counter(p)
        if max(multiplicities.values())==3:
            (f,m),(g,n)=multiplicities.most_common()
            assert f in (4,5,6) or (f,g)==(7,3)
            rows=[(frame.dot(v,v),tuple(sorted(int(x) for x,y in zip(h,v) if not y)),r)
                  for _,(h,v,r) in triple_frames(f,g)]
        else:
            rows=line_rows(p)
        for Q,d,r in rows:
            if d.count(1)!=3 and possible(s,Q,12,r):
                hits.add((p,Q,r))
    assert hits=={
        ((3,4,8,128),218,F(7992,11881)),((3,4,8,128),218,F(3889,11881)),
        ((3,4,8,200),86,F(1312,1849)),((3,4,8,200),86,F(537,1849)),
        ((3,4,11,11),341,F(407,961)),((3,4,11,11),341,F(554,961)),
        ((3,4,13,13),41,F(465,1681)),((3,4,13,13),41,F(1216,1681))}
    assert all((12*w*w-20)%25 for w in range(25))
    assert all((12*w*w-4)%5 for w in range(5))
    assert not line_rows((3,4,6,24))
    census()
    print('1,059 reciprocal profiles, four preliminary lines, and nine modeled field-twelve rings verified.')


if __name__=='__main__':
    run()
