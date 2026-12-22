"""The rational singleton in the presence of a quadratic pair.

The functions generating the small ray list and the possible indicator
values are the same ones as in the bounded case. Here t and Q vary
over intervals owing to the omitted singleton.
"""
from collections import Counter
from fractions import Fraction as Fr

from quarticbounded import (
    axes, group, mass, integer_indicators, pair_indicators
)


def run():
    if not __debug__:
        raise SystemExit('Use Python without -O or PYTHONOPTIMIZE')
    c=Counter()
    rows=[]
    err=Fr(9,1000)
    for r in range(4,26):
        for block in integer_indicators(r,1):
            assert 1000*(1+block.c)<578*r
    for g in axes():
        if g>=100:continue
        for p in group(5,g):
            if 10*p.u<3*p.m:continue
            a=mass(p)
            delta2=a*a*p.V/(p.V+4)
            for r in range(4,26):
                hi=1-a-Fr(1,r)
                lo=hi-Fr(1,100000)
                if hi<Fr(38,100) or lo>Fr(448,1000):continue
                if g==5 and (lo-Fr(1,10**8))**2+2*delta2>Fr(1,5):continue
                c['mass']+=1
                for block in integer_indicators(r,1):
                    k=block.c
                    for f in pair_indicators(p,1):
                        b=Fr(f.c,p.m)
                        Q=1-b-Fr(k,r)
                        upper=min(Q+err,Fr(448,1000),Fr(895,1000)-lo)
                        if upper<Q-err or upper+2*hi<Fr(1275,1000):continue
                        if upper<2*(lo**2+2*a*a+Fr(4,r*r))-1:continue
                        c['indicator']+=1
                        if 2*b*b+Fr(4*k*k,r*r)+max(0,Q-err)**2>1:continue
                        if 2*(2*a+b)**2+Fr(4*(2+k)**2,r*r)>4-Fr(275,1000)**2:continue
                        c['constant']+=1
                        assert g*p.Y%p.n==0
                        if (g*p.Y//p.n+abs(f.y))**2>2*p.m*p.m:continue
                        rows.append((p.g,p.m,p.V,r,k,f.c,f.y))
                        assert g!=5 and (f.c*p.V+p.u*p.Y*f.y)%(2*p.m)
    assert len(rows)==2
    print('Large rational singleton, mass and moment tests',c['mass'],c['indicator'],c['constant'])
    print('Two failed congruences',rows)


if __name__=='__main__':
    run()
