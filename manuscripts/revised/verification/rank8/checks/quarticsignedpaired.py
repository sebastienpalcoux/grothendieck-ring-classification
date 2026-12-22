"""The two projections when the signed mass is larger and H > 1."""
from collections import Counter
from math import gcd
from pathlib import Path
import json
import sys
from quarticsignedequalnorm import B as GRID, q, r, le, mul, add, verify
from quarticsignedspread import cuts
from quarticsignedbalance import lower, SECOND
from quarticsignedjoint import one


def space(ds):
    c=cuts(ds)
    c.rows.extend([le(mul(-1,r[i]),-v*GRID//100000)
                   for i,v in enumerate(lower(ds))])
    assert max(SECOND[ds][0])<=40 and sum(lower(ds))>=2000
    return c


LOW = {
    (8, 12, 24): (30, 100, 200),
    (8, 13, 104): (3000, 6000, 12000),
    (8, 16, 16): (30, 100, 30),
    (5, 8, 40): (0, 0, 200),
    (5, 12, 60): (0, 100, 1000),
    (5, 24, 120): (200, 3000, 6000),
    (5, 28, 140): (6000, 12000, 12000),
    (5, 13, 65): (0, 1000, 6000),
    (5, 17, 85): (500, 3000, 6000),
    (5, 21, 105): (1000, 6000, 12000),
    (5, 29, 145): (6000, 12000, 12000),
    (5, 20, 20): (0, 30, 30),
    (5, 40, 40): (100, 1000, 1000),
    (5, 15, 15): (0, 200, 200),
    (17, 17, 17): (6000, 6000, 6000),
}
SMALL = [
    ((5, 8, 40), 0, (0, 1000, 500), (12000, 500, 6000), 45),
    ((5, 8, 40), 1, (3000, 0, 3000), (500, 6000, 6000), 71),
    ((5, 12, 60), 0, (0, 6000, 6000), (12000, 3000, 12000), 45),
    ((5, 13, 65), 0, (0, 6000, 6000), (12000, 12000, 12000), 45),
    ((5, 20, 20), 0, (0, 1000, 1000), (12000, 1000, 1000), 45),
    ((5, 15, 15), 0, (0, 6000, 6000), (12000, 6000, 6000), 45),
]

DATA=Path(__file__).with_suffix('.json')
def bounds(find=False):
    if find:from quarticsignedequalnorm_find import Oracle
    data=[] if find else json.loads(DATA.read_text())
    assert set(LOW)==set(SECOND)
    j=0
    for ds,L in LOW.items():
        C=space(ds)
        if find:O=Oracle(C)
        tests=[(q[i],v) for i,v in enumerate(L) if v]
        if ds==(5,8,40):tests.append((add(q[0],q[1]),200))
        for a,v in tests:
            extra=[le(a,v*GRID//100000)]
            if find:data.append(O.certificate(extra,(),()))
            assert data[j] and verify(C,data[j],extra,(),()),(ds,v)
            j+=1
    assert {(ds,i) for ds,L in LOW.items() for i,v in enumerate(L) if not v} == {(ds,i) for ds,i,*_ in SMALL}
    for ds,i,A,B,top in SMALL:
        assert ds[i] in (5,8)
        assert (top*100-3)**2*ds[i] > 10000**2*gcd(ds[i],4)
        C=space(ds)
        if find:O=Oracle(C)
        for arr,caps in ((q,A),(r,B)):
            for W,v in zip(arr,caps):
                if not v:continue
                extra=[le(q[i],GRID//10000),le(W,v*GRID//100000)]
                if find:data.append(O.certificate(extra,(),()))
                assert data[j] and verify(C,data[j],extra,(),()),(ds,i,v)
                j+=1
    assert j==len(data)
    if find:DATA.write_text(json.dumps(data,separators=(',',':'))+'\n')
    print('lower bounds',j,flush=True)

def run(find=False):
    bounds(find)
    for group in [[(ds,None,LOW[ds],lower(ds),min(98,SECOND[ds][1]+1)) for ds in LOW],SMALL]:
        root=Counter();comp=Counter()
        for ds,j,low,v,top in group:
            x,y=one(ds,j,low,v,top,10000 if j is None else 10**16)
            root.update(x);comp.update(y)
        print('E',dict(root),'F',dict(comp))
        assert root['survive']==0

if __name__=='__main__':
    run('--find' in sys.argv)
