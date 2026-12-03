"""Exact complementary frames and indicator bound for J = 72 + 48 sqrt(2)."""
from fractions import Fraction as F
from functools import reduce
from itertools import product
from math import gcd
from collections import Counter
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'classification'))
from verify_quadratic_lowmass import sphere,dot,det,groups,move,perms,normalize

def check():
    shapes={min(move(g,p) for p in perms) for g in groups(4,2)}
    counts=Counter()
    for disc,r,t in sorted(shapes):
        bs=[(0,)+b for b in sphere(18,5) if not dot(t[1:],b) and not dot(r[1:],b)]
        for cc in sphere(35,5):
            c=(1,)+cc
            if dot(r,c) or dot(t,c): continue
            for b in bs:
                if dot(c,b)!=24: continue
                counts['frames']+=1
                rows=[row[1:] for row in (r,t,c,b)]
                v=(0,)+tuple((-1)**j*det([row[:j]+row[j+1:] for row in rows]) for j in range(5))
                v=normalize(tuple(x//reduce(gcd,v) for x in v))
                if min(v)<0: continue
                h=tuple(4*(i==0)-r[i]-c[i]+F(4,3)*b[i] for i in range(6))
                if any(not v[i] and (h[i].denominator!=1 or h[i]<1) for i in range(6)):continue
                counts['positive']+=1
                inv=[i for i in range(6) if not v[i] and h[i]==1]
                if any(b[i] or abs(c[i])!=1 for i in inv):continue
                if len(inv)>=3:
                    assert len(inv)==4
                    counts['four invertibles']+=1
                    continue
                counts['admissible']+=1
                assert len(inv)==2
                assert any(list(zip(h,v)).count((x,y))==1 for x,y in zip(h,v) if y)
                w=tuple((b[i]-F(2,3)*c[i])/4 for i in range(6))
                for tail in product((-1,0,1),repeat=5):
                    sig=(1,)+tail
                    if any(sig[i]!=1 for i in inv):continue
                    if any((sig[i]==0) != (disc<0 and t[i]!=0) for i in range(6)):continue
                    def norm2(sign):
                        return F((h[0]+sign*dot(h,sig))**2,32)+(w[0]+sign*dot(w,sig))**2
                    assert max(norm2(1),norm2(-1))>F(25,64)
    print(counts)
    assert counts==Counter({'frames':528,'positive':37,'admissible':16,'four invertibles':4})

if __name__=='__main__':
    check()
