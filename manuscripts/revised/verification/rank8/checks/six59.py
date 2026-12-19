"""The rational supplementary columns at conductors 5 and 9."""
from fractions import Fraction as F
from math import isqrt
from collections import Counter
from sixpositive import distinct, equal


def rational():
    w0 = F(101,1000)
    eq = list(equal(5,9,w0))
    assert eq == [(8,0),(9,2)]+[(12,i) for i in range(4)]+[
        (16,i) for i in range(5)]+[(18,2)]
    counts = Counter()
    for f,g,u,v,r,l in distinct(5,9,w0,2048):
        if f*g%3==0 and isqrt(f*g)**2==f*g:
            continue
        counts[f,u] += 1
        if (f,u)==(8,2):
            assert g>=72 and (r,l) in [(0,0),(1,0),(1,2)]
            continue
        w,T = F(1,f)+F(1,g),F(u,f)+F(v,g)
        R = w if f*g%3 else min(w+T/2,5*w-2*T)
        if f==9 and g%3:
            R = F(1,g)
        assert 2-w-T>=F(152,100)
        assert 13694-1000*(18*w+9*T+10*R)>60*(145 if f==9 else 136)
    assert sorted(counts.items()) == [
        ((8,0),293), ((8,2),46), ((9,1),9), ((16,0),1), ((16,2),1)]
    print("Conductors 5 and 9, equal",eq)
    print("Conductors 5 and 9, distinct by (f,u)",sorted(counts.items()))


def run():
    rational()


if __name__=="__main__":
    run()
