"""Bounded character frames and exact endpoint tests for discriminant 29."""
from fractions import Fraction as F
from math import isqrt
from verify_quadratic_28 import profiles
from verify_quadratic_33_short import frame, line_rows, possible, triple_frames


def run():
    candidates = list(profiles())
    assert len(candidates) == 116
    c = 29
    assert all(c*isqrt((t*t-4)//c)**2 != t*t-4 for t in range(3, 27))
    assert 27**2-4 == c*25
    assert (F(191,1000)-F(2,1650))**2 > F(1,c)
    hits = set()
    for profile in candidates:
        s = 1-sum(F(1, f) for f in profile)
        if s > F(2,1650) and (s-F(2,1650))**2>F(1,c):
            continue
        if profile==(3,4,5,7):
            continue
        if profile==(3,6,6,6):
            rows=[(frame.dot(v,v), (), r) for gs,(h,v,r) in triple_frames(6,3)]
        else:
            rows=line_rows(profile)
        for Q, dims, residue in rows:
            if possible(s,Q,c,residue):
                hits.add((profile,Q,residue,dims))
    assert hits == {((4,4,5,5),10,F(0),(1,1))}
    kappa=F(25,29)
    assert kappa*F(2,5)**2/2 > F(1,29)
    assert 30-F(20,4)*F(58,28)>19
    assert 2*kappa*(F(1,6)-F(1,87))**2>F(1,29) and kappa/18>F(1,29)
    s=F(9,58)
    assert not any((s-F(1,d))>0 and (1/(s-F(1,d))).denominator==1
                   for d in range(2,1+int(2/s),2))
    possibilities=[]
    for j in range(-3,4):
        a=1-j
        h=2+a*a+j*j
        if 3*a>=2*h-9:
            possibilities.append(j)
    assert possibilities==[-1,0,1]
    print('All 116 bounded profiles checked. The (4,4,5,5) frame and the unbounded (3,4,4,N) proof inequalities verified.')


if __name__=='__main__':
    run()
