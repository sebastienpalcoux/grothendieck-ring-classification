"""Rational ordinary lengths beside a long pair at eight."""
from collections import Counter
from itertools import combinations_with_replacement as multisets
import json
from pathlib import Path
from quarticlongordinary import rational
from quarticlongresidue import build, shortlist
from quarticlongcuts import F

def make(i,H,B=None):
    K=build(shortlist()[i])
    if B is not None:
        for x,b,t in zip(K.B,K.data[5],B,strict=True):
            K.eq(x,F(t,b.m))
    o=K.ordinary([],[h if h>0 else (0,F(1,-h)) for h in H])
    I=[j for j,h in enumerate(H) if h>0 and h%3]
    if I:
        K.norm(1+2*K.t+K.Q,[(o[j],F(1,16)) for j in I]+
               [(1-sum(o[j] for j in I),F(8-len(I),16))])
    return K,o

def cases():
    yield (8,8,8,-16)
    for H in multisets((8,12,16,-20),4):
        if H[2]==8 or sum(F(1,abs(h)) for h in H)<F(6,25): continue
        yield H

def first(test):
    rest=[]
    for i in rational:
        for H in cases():
            if test('lengths',make(i,H)[0]):rest.append((i,H))
    return rest

def second(test):
    for i in (7,10,17,69):
        lists=[(8,8,12,-96)]
        if i in (7,10):lists.append((8,8,16,-32))
        if i==10:lists.extend(((8,8,-20,-20),(8,12,16,-96)))
        for H in lists:
            for B in ([(1,1),(1,3)] if i==10 and 12 not in H else [None]):
                K,o=make(i,H,B)
                if 12 in H:
                    j=H.index(12)
                    K.norm((1+2*K.t+K.Q)/4,[(K.s,1),(2*(o[j]+o[3]),2)]+
                           [(2*o[k],1) for k in range(3) if k!=j])
                assert not test('last length',K),(i,H,B)

remaining={
    (8,8,-20,-20):(10,),
    (8,8,8,-16):(7,10,13,17,37,40,69,72),
    (8,8,12,-20):(7,10,17,37,69),
    (8,8,12,12):(7,10,13,17,37,69,72),
    (8,8,12,16):(7,10,17,37,69),
    (8,8,16,-20):(7,10),
    (8,8,16,16):(7,10),
    (8,12,12,-20):(10,),
    (8,12,12,12):(7,10,37),
    (8,12,12,16):(10,),
    (8,12,16,-20):(10,),
    (8,12,16,16):(10,),
    (12,12,12,12):(10,),
    (12,12,12,16):(10,),
}

def run():
    if not __debug__:raise SystemExit('Enable assertions')
    path=Path(__file__).with_suffix('.json')
    data=iter(json.loads(path.read_text()))
    counts=Counter()
    def test(name,K):
        c=next(data)
        if c is None:return True
        assert K.verify(c),name
        counts[name]+=1
        return False
    rest=first(test)
    assert set(rest)=={(i,H) for H,J in remaining.items() for i in J}
    second(test)
    assert next(data,False) is False
    print('Rational ordinary lengths',sorted(counts.items()))
if __name__=='__main__':run()
