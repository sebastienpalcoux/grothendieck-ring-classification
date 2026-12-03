"""Check the one-pair frame sieve after the inert-three exclusion at 41 and 44."""
from pathlib import Path
import json
from verify_quadratic_73_77 import F,isqrt,line_rows,possible,frame


def profiles(p=(),left=4,w=F(0)):
    if not left:
        if F(27,32)<=w<=F(14,15):
            yield p
        return
    assert w<F(27,32)
    for f in range(p[-1] if p else 3,1+int(left/(F(27,32)-w))):
        q=p+(f,)
        if q not in ((3,3,3),(3,3,4),(3,3,5),(3,3,6)):
            yield from profiles(q,left-1,w+F(1,f))


def low_44():
    data=json.loads((Path(__file__).resolve().parents[1]/'rank6_atlas_crosswalk.json').read_text())
    for item in data['modeled']+data['unresolved']:
        N=item['N']
        C=[[sum(m[i][k]*m[j][k] for m in N for k in range(6)) for j in range(6)] for i in range(6)]
        P=[[sum(C[i][k]*C[k][j] for k in range(6))-132*C[i][j]+792*(i==j)
            for j in range(6)] for i in range(6)]
        assert frame.det(P)


def check():
    cap=F(5,32)
    small=[]
    for c in (41,44):
        T=int(2*(c*cap**2+1)/(c*cap**2-1))
        for t in range(3,T+1):
            if c*cap**2*(t-2)<t+2 and c*isqrt((t*t-4)//c)**2==t*t-4:
                small.append((c,t))
    assert small==[(44,20)]
    low_44()
    data=list(profiles());assert len(data)==162 and max(t[-1] for t in data)==96
    got=set()
    for tup in data:
        if tup[:2]==(3,3) and any(f%3 for f in tup[2:]):
            continue
        s=1-sum(F(1,f) for f in tup)
        for Q,dims,r in line_rows(tup):
            for c in (41,44):
                if possible(s,Q,c,r):
                    got.add((tup,c,Q,dims,r))
    assert got=={((3,4,4,33),44,6,(1,1,2),F(i,9)) for i in (4,5)}|{((4,4,5,5),41,10,(1,1),0)}
    print('162 profiles. The 44-field has one family in two orientations, the 41-field one family.')


if __name__=='__main__':
    check()
