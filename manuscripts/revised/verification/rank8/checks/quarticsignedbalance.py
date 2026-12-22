"""Large quartic supplementary orbit at s<t and the case of equal norms.

An integer verifier for the two rounds of linear inequalities.
Optional --find uses a numerical search for the inequalities.
"""
import json
import sys
from pathlib import Path
import quarticsignedequalnorm as m
from quarticsignedequalnorm import B, q, r, p, t, le, mul
from quarticsignedspread import cuts

DATA = Path(__file__).with_suffix('.json')

# For each position, threshold for its supplementary reciprocal in
# units of 10^-5, then lower bounds on q in the same units and
# upper bounds on p in 10^-2 for the conditional test.
FIRST = {
    ((8, 12, 24), 0): (600, (2000, 500, 500), (30, 30, 30)),
    ((8, 12, 24), 1): (2000, (50, 5000, 500), (30, 30, 30)),
    ((8, 12, 24), 2): (2000, (200, 500, 5000), (30, 30, 30)),
    ((8, 13, 104), 0): (2000, (5000, 5000, 5000), (12, 12, 12)),
    ((8, 13, 104), 1): (2000, (5000, 5000, 5000), (12, 12, 12)),
    ((8, 13, 104), 2): (2000, (5000, 5000, 5000), (12, 12, 12)),
    ((8, 16, 16), 0): (1000, (500, 200, 200), (30, 30, 30)),
    ((8, 16, 16), 1): (2000, (50, 500, 500), (30, 30, 30)),
    ((5, 8, 40), 0): (300, (5000, 200, 5000), (30, 30, 35)),
    ((5, 8, 40), 1): (300, (200, 2000, 2000), (30, 30, 30)),
    ((5, 8, 40), 2): (2000, (5000, 500, 5000), (30, 30, 35)),
    ((5, 12, 60), 0): (2000, (5000, 50, 5000), (30, 22, 30)),
    ((5, 12, 60), 1): (1000, (50, 5000, 5000), (22, 22, 30)),
    ((5, 12, 60), 2): (2000, (5000, 5000, 5000), (22, 22, 30)),
    ((5, 24, 120), 0): (2000, (5000, 5000, 5000), (12, 12, 16)),
    ((5, 24, 120), 1): (2000, (5000, 5000, 5000), (12, 12, 12)),
    ((5, 24, 120), 2): (2000, (5000, 5000, 5000), (12, 12, 12)),
    ((5, 28, 140), 0): (2000, (5000, 5000, 5000), (12, 12, 12)),
    ((5, 28, 140), 1): (2000, (), ()),
    ((5, 28, 140), 2): (2000, (), ()),
    ((5, 13, 65), 0): (2000, (5000, 5000, 5000), (22, 22, 22)),
    ((5, 13, 65), 1): (2000, (5000, 5000, 5000), (16, 22, 22)),
    ((5, 13, 65), 2): (2000, (), ()),
    ((5, 17, 85), 0): (2000, (5000, 5000, 5000), (22, 16, 22)),
    ((5, 17, 85), 1): (2000, (), ()),
    ((5, 17, 85), 2): (2000, (), ()),
    ((5, 21, 105), 0): (2000, (5000, 5000, 5000), (12, 12, 12)),
    ((5, 21, 105), 1): (2000, (), ()),
    ((5, 21, 105), 2): (2000, (), ()),
    ((5, 29, 145), 0): (2000, (), ()),
    ((5, 29, 145), 1): (2000, (), ()),
    ((5, 29, 145), 2): (2000, (), ()),
    ((5, 20, 20), 0): (1000, (5000, 200, 200), (30, 30, 30)),
    ((5, 20, 20), 1): (1000, (50, 5000, 5000), (30, 30, 30)),
    ((5, 40, 40), 0): (2000, (5000, 2000, 5000), (16, 22, 16)),
    ((5, 40, 40), 1): (2000, (2000, 5000, 5000), (12, 16, 16)),
    ((5, 15, 15), 0): (2000, (5000, 5000, 5000), (30, 35, 35)),
    ((5, 15, 15), 1): (2000, (5000, 5000, 5000), (30, 35, 35)),
    ((17, 17, 17), 0): (2000, (5000, 5000, 5000), (12, 12, 12)),
    ((17, 17, 17), 1): (2000, (5000, 5000, 5000), (12, 12, 12)),
}

# Global upper bounds in 10^-2 on p and t.
SECOND = {
    (8, 12, 24): ((25, 28, 32), 90),
    (8, 13, 104): ((11, 11, 11), 82),
    (8, 16, 16): ((28, 32, 32), 90),
    (5, 8, 40): ((32, 28, 36), 99),
    (5, 12, 60): ((25, 25, 28), 95),
    (5, 24, 120): ((11, 11, 15), 82),
    (5, 28, 140): ((11, 11, 11), 55),
    (5, 13, 65): ((20, 25, 25), 90),
    (5, 17, 85): ((20, 20, 28), 82),
    (5, 21, 105): ((15, 20, 15), 82),
    (5, 29, 145): ((11, 11, 11), 55),
    (5, 20, 20): ((28, 32, 28), 95),
    (5, 40, 40): ((15, 20, 20), 82),
    (5, 15, 15): ((28, 36, 36), 90),
    (17, 17, 17): ((15, 20, 20), 70),
}


def lower(ds):
    return tuple(FIRST[ds,j if j<2 or ds[1]!=ds[2] else 1][0] for j in range(3))


def norms(ds,LL,U):
    M=1+max(u*1000//l for u,l in zip(U,LL))
    H,C=m.primitive(ds,M);d={}
    for w,n,v in C:
        for k in range(1,M+1):
            z=m.rounded(H,v,k,M)
            if any((a-1)*l>=u*B*1000 for a,l,u in zip(z[1:],LL,U)):break
            assert z[1:] not in d
            d[z[1:]]=n*k**4
    return d


def alphas(ds,a,u,N):
    M=1+max(w*1000//j for w,j in zip(u,a))
    H,C=m.primitive(ds,M)
    for w,n,v in C:
        if N%n:continue
        k=m.isqrt(m.isqrt(N//n))
        if n*k**4!=N or k>M:continue
        z=m.rounded(H,v,k,M)
        if z[0]-1>=B or min(z[1:])>=B+2:continue
        if any((v-1)*l>=y*B*1000 for v,l,y in zip(z[1:],a,u)):continue
        yield z[1:]

def run(find=False):
    if find:
        from quarticsignedequalnorm_find import Oracle
    data=[] if find else json.loads(DATA.read_text())
    i0=[0]
    totals=[0]*7
    def prove(extra=(),Z=(),A=(),optional=False):
        if find:
            item=O.certificate(extra,Z,A)
            data.append(item)
        item=data[i0[0]]
        i0[0]+=1
        if optional and item is None:
            return False
        assert item and m.verify(c,item,extra,Z,A),(ds,Z,A,extra)
        return True

    assert set(SECOND)==set(m.fields())
    for ds in m.fields():
        for j in range(2 if ds[1]==ds[2] else 3):
            c=cuts(ds)
            if find:O=Oracle(c)
            h,L,U=FIRST[ds,j]
            rows=[le(r[j],h*B//100000)]
            totals[0]+=1
            if not L:
                prove(rows)
                continue
            for i in range(3):
                prove(rows+[le(q[i],L[i]*B//100000)])
                prove(rows+[le(mul(-1,p[i]),-U[i]*B//100)])
            for A in m.alphas(ds,L,U):
                totals[1]+=1
                if min(A)>=B+2:continue
                totals[2]+=1
                prove(rows,A=A)
        LL=lower(ds)
        U,top=SECOND[ds]
        c=cuts(ds)
        c.rows.extend([le(mul(-1,r[i]),-v*B//100000) for i,v in enumerate(LL)])
        if find:O=Oracle(c)
        for i in range(3):
            prove([le(mul(-1,p[i]),-U[i]*B//100)])
        prove([le(mul(-1,t),-top*B//100)])
        ns=norms(ds,LL,U)
        for Z in m.possibilities(ds,LL,U,top):
            totals[3]+=1
            if prove(Z=Z,optional=True):continue
            totals[4]+=1
            if find:O=Oracle(c)
            for i in range(3):
                prove([le(q[i],B//100)],Z=Z)
            for A in alphas(ds,(1000,)*3,U,ns[Z]):
                totals[5]+=1
                prove(Z=Z,A=A)
        if find:
            print(ds,totals,flush=True)
            DATA.write_text(json.dumps(data,separators=(',',':'))+'\n')
    assert len(data)==i0[0]
    totals[6]=sum(bool(w) for w in data)
    print('Large signed orbit, conditional bounds and equal norms',*totals)


if __name__=='__main__':
    run('--find' in sys.argv)
