"""One unbounded moving pair over Q(sqrt(5)), all other codegrees rational."""
from fractions import Fraction as Q
from itertools import combinations_with_replacement

from highpu import operators
from threefixed import static_data


def coarse():
    for a,b,h in combinations_with_replacement(range(4,13),3):
        if b==4:continue
        u=1-Q(1,a)-Q(1,b)-Q(1,h)
        for l in range(h,513):
            s=u-Q(1,l)
            if s>Q(391,1000):break
            fs=(a,b,h,l)
            for v in static_data(fs):
                z=tuple(t/f for t,f in zip(v,fs))
                d=1-sum(z)
                if 5*(4*s+d)**2>9:continue
                if d*d+2*sum(t*t for t in z)>1:continue
                if d*d/s+sum(t*w for t,w in zip(z,v))>8:continue
                if any(5*(i*s+sign*d)**2>cap**2 for i,sign,cap in operators(5)):continue
                L=s*s+sum(Q(2,f*f) for f in fs)
                if d<max(3*L-1-s,-3+4*s+2*(1-s)**2/(1-L),2*s-1,-2*s):continue
                yield fs,v,s,d


def dyadic(rows):
    assert {f for fs,*_ in rows for f in fs if fs.count(f)>1}=={5,6,7,8,10,12}
    for fs,v,s,d in rows:
        # Check the possible repeated orbits at valuation one.
        if any(f%4==2 for f in fs):
            assert all(fs.count(g)==1 or g in (5,6,7,8,10) for g in fs)
            if fs.count(10)==2:assert fs in ((4,5,10,10),(4,6,10,10))
            if sum((b-1)/f for b,f in zip(v,fs) if f%4==2):continue
            assert fs.count(6)==2 and v[fs.index(6)]==1
        yield fs,v,s,d


def rest(rows):
    for fs,v,s,d in rows:
        if 6 in fs:
            assert fs.count(6)==2 and any(f%3 for f in fs)
            continue
        if 7 in fs:
            assert [f for f in fs if f%7==0] in ([7],[7,7],[7,28])
            continue
        yield fs,v,s,d


def concluded(rows):
    for fs,v,s,d in rows:
        if 5 not in fs:
            assert fs==(4,8,8,8) and v==(2,2,2,2)
            yield fs,v,s,d
            continue
        assert all(fs.count(f)==1 or f==5 for f in fs if f%5==0)
        if fs.count(5)>2:continue
        if fs.count(5)==1:
            if 5*s*s>Q(9,16):continue
            assert fs[0]==4 and 8 in fs
            if v[0]==0:assert fs==(4,5,8,8) and v==(0,1,3,3)
        else:
            if fs[0]==4 and v[0]==2:continue
            assert 20*s*s>1 and 5*(2*s+d)**2>1 and 2*s+d>0


def run():
    rows=list(coarse())
    print("Golden field, four fixed rational codegrees:",len(rows))
    rows=list(dyadic(rows))
    print("After the valuation-one indicator sum:",len(rows))
    rows=list(rest(rows))
    print("After the sixes and sevens:",len(rows))
    last=[(fs,tuple(map(int,v))) for fs,v,s,d in concluded(rows)]
    print("Without five:",last)


if __name__=="__main__":
    run()
