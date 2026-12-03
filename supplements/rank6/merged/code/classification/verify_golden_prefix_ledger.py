"""Reciprocal denominator ledger for the golden one-pair sector above 3500."""
from fractions import Fraction as F
from math import isqrt


def ledger():
    bounded=[]
    escaping=[]
    lower=F(69,125)
    def visit(prefix,left,mass):
        if not left:
            if lower<=mass<=F(14,15):
                bounded.append(prefix)
            return
        if mass>=lower:
            assert left==1
            escaping.append(prefix)
            return
        for f in range(prefix[-1] if prefix else 4,int(left/(lower-mass))+1):
            visit(prefix+(f,),left-1,mass+F(1,f))
    visit((),4,F(0))
    return bounded,escaping


def run():
    assert (F(56,125)-F(2,3500))**2>F(1,5)
    bounded,escaping=ledger()
    assert len(bounded)==2597 and max(p[-1] for p in bounded)==500
    expect={(4,4,k) for k in range(4,20)}|{(4,5,k) for k in range(5,10)}
    expect|={(4,6,6),(4,6,7),(5,5,5),(5,5,6)}
    assert set(escaping)==expect
    assert (F(17,38)-F(1,6500)-F(6,6500**2))**2>F(1,5)
    assert len({m*b*b for m in (19,95) for b in range(1,isqrt(6500//m)+1)})==26
    print('2,597 bounded reciprocal profiles, 25 initial escaping prefixes, and the 6,500 cap at prefix (4,4,19) verified.')


if __name__=='__main__':
    run()
