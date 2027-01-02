"""Match the three NC models and the independently constructed spider ring."""
from common import HERE,BASE
import sys
import json
from itertools import permutations
sources=HERE.parent/'companions'
sys.path[:0]=[str(BASE),str(sources/'spider')]
import catalogue
import spider

def matches(A,B):
    I=range(7)
    for rest in permutations(range(1,7)):
        p=(0,)+rest
        if all(A[i][j][k]==B[p[i]][p[j]][p[k]] for i in I for j in I for k in I):
            yield p

def verify():
    cat={r['number']:r['N'] for r in catalogue.load()}
    nc=json.loads((sources/'noncommutative'/'fusion_rings.json').read_text())
    assert len(nc)==3
    assert nc[2]['multiplication']==json.loads((sources/'morita'/'candidate.json').read_text())
    print('Exceptional NC tensor identical to Morita candidate.')
    for number,A in zip((14,20,33,31),[r['multiplication'] for r in nc]+[spider.products()],strict=True):
        good=list(matches(A,cat[number]))
        assert len(good)>0,number
        if number==33:
            assert (0,2,3,5,6,4,1) in good
        if number==31:
            assert tuple(range(7)) in good
        print(number, 'source -> catalogue', good[0], 'matches',len(good))
        print('  catalogue order from source',tuple(good[0].index(j) for j in range(7)))

if __name__=='__main__':verify()
