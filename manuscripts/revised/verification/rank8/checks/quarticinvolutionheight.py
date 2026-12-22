"""Exact height calculation at a moving involution.
Run with Python 3.10 or later, C++17, and GMP with C++ headers.
The conductor triples come from quarticinvolutionlists.py.
"""
from bisect import bisect_left, bisect_right
from math import gcd
import os
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory
from quartic_field import positive_pell
from quarticsignedunits import tab, test

FIELDS = ((5,8,40),(5,12,60),(8,5,40),(8,12,24),(12,5,60),(12,8,24))


def limits():
    ds=sorted({j for r in FIELDS for j in r})
    units=[(d,*next(positive_pell(d,10**4))) for d in ds]
    rows=[(len(ds),len(FIELDS)),*units,*FIELDS]
    text=''.join(' '.join(map(str,r))+'\n' for r in rows)
    with TemporaryDirectory() as temp:
        exe=Path(temp)/'quarticinvolutionheight'
        execute([os.environ.get('CXX','c++'),'-std=c++17','-O3',
             str(Path(__file__).with_suffix('.cc')),'-o',str(exe),
             '-lgmpxx','-lgmp'],check=True)
        res=execute([str(exe)],input=text,text=True,stdout=PIPE,check=True)
    out={}
    print('Fields, main terms, gcd bits, pairs, maximum pair gcd, bit limit')
    for row in res.stdout.splitlines():
        d,b,c,n,h,p,B,l=map(int,row.split())
        print(row)
        assert B>0 and n>0 and l<=1200
        out[d,b,c]=l
    assert sorted(out)==list(FIELDS)
    return out


def check(d,b,c,n):
    # A small second pass using the actual three gcds.
    A,B,C=[tab(j,1,n) for j in (d,b,c)]
    delta=d*b*c
    pairs=[]
    for p in B:
        start=bisect_left(C,((p[0]+1199)//1200,))
        end=bisect_right(C,(1200*p[0]+1,))
        for q in C[start:end]:
            pairs.append((p,q,gcd(p[1],q[1])))
    count=survivors=0
    smallest=None
    for w in A:
        if w[0]<10**17:continue
        cap=w[0]//10**16
        cache={}
        def common(b):
            if b not in cache:cache[b]=gcd(w[1],b)
            return cache[b]
        for p,q,z in pairs:
            if p[0]>cap:break
            if q[0]>cap:continue
            count+=1
            r=20000*delta*z*common(p[1])*common(q[1])
            if w[0]>r*r:continue
            survivors+=1
            den=test(w,p,q,delta,1)
            assert den>10**6
            smallest=den if smallest is None else min(den,smallest)
    return count,survivors,smallest


def run():
    if not __debug__:raise SystemExit('Enable assertions')
    out=limits()
    print('Fields, triples, surviving triples, minimum denominator')
    for row,n in out.items():
        print(*row,*check(*row,n))

if __name__=='__main__':run()
