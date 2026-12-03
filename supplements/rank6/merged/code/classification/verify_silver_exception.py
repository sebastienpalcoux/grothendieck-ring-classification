from fractions import Fraction as F
from functools import reduce
from math import gcd
from collections import Counter
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'classification'))
from verify_quadratic_lowmass import sphere,dot,det,groups,move,perms,normalize

def exceptional():
    shapes={min(move(g,p) for p in perms) for g in groups(4,2)}
    counter=Counter()
    assert len(shapes)==14
    for disc,r,t in sorted(shapes):
        for cc in sphere(5,5):
            c=(1,)+cc
            if dot(r,c) or dot(t,c):continue
            for bb in sphere(3,5):
                b=(0,)+bb
                if dot(r,b) or dot(t,b) or dot(c,b)!=3:continue
                counter['frames']+=1
                rows=[row[1:] for row in (r,t,c,b)]
                v=(0,)+tuple((-1)**j*det([row[:j]+row[j+1:] for row in rows]) for j in range(5))
                v=normalize(tuple(x//reduce(gcd,v) for x in v))
                if min(v)<0:continue
                h=tuple(6*((i==0)-F(r[i],4)-F(c[i]-b[i],3)) for i in range(6))
                if any(not v[i] and (h[i].denominator!=1 or h[i]<1) for i in range(6)):continue
                Q=dot(v,v)
                counter['positive',Q]+=1
                if Q==6:
                    assert sorted(zip(h,v))==[(0,1),(0,1),(0,2),(1,0),(1,0),(2,0)]
    assert counter==Counter({'frames':192,('positive',6):8,('positive',24):4})
    return counter

if __name__=='__main__':
    print(exceptional())
