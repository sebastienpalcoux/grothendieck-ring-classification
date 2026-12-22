"""Equal second indicators for conductor sixty in class 1791."""
from collections import Counter
from fractions import Fraction as F
from pathlib import Path
from subprocess import run as execute, PIPE
from tempfile import TemporaryDirectory
import os

from oct60base import root_bounds, tiny, zero
from oct60half import lower
import oct60wide

source = Path(__file__).resolve()


def flags():
    records = {}
    lines = iter(source.with_suffix('.txt').read_text().splitlines())

    def read(n):
        row = tuple(map(F, next(lines).split()))
        assert len(row)==n
        return row

    for _ in range(475):
        h = tuple(map(int, next(lines).split()))
        key, method = h[:-1], h[-1]
        assert len(key)==12 and key not in records
        k = tuple(F(t,32) for t in key)
        if method==0:
            assert lower(k,read(3)) > 0
            records[key] = 0
            continue
        assert method==1
        l,*w = read(4)
        assert F(92,1000) < l < F(1,7) and lower(k,w,t=1)>l+tiny
        m,M = read(7),read(7)
        for j in range(7):
            assert m[j]<M[j]
            u = tuple(F(int(i==j)) for i in range(7))
            assert lower(k, read(3), [-m[j]*x for x in u], u)>0
            assert lower(k, read(3), [M[j]*x for x in u], [-x for x in u])>0
        A = [a*b for a,b in zip(m,M)]
        B = [-a-b for a,b in zip(m,M)]
        assert lower(k,read(3),A,B)>-F(5,2)
        assert 8-(root_bounds(6*(1-l))[1]-root_bounds(l)[0])**2>F(37,10)+tiny
        row = tuple(map(F,next(lines).split()))
        assert row[0] in (0,1,2) and len(row)==max(row[0],1)
        if not row[0]:
            records[key] = 2
            continue
        records[key] = 1
        for r in row[1:] + (F(1,7),):
            h = read(11)
            t,a,w = h[0],h[1:8],h[8:]
            assert 0<t<12 and l<r<=F(1,7)
            v = lower(k,w,[-x*x for x in a],[2*x for x in a],t)
            for x in (l,r):
                assert v>7-30*x-12*root_bounds(x*(1-6*x))[0]+t*x+F(1,100000)
            l = r
    assert not list(lines)
    assert Counter(records.values())=={0:40,1:189,2:246}
    return records


def inputs():
    data = flags()
    return oct60wide.inputs()+str(len(data))+'\n'+''.join(
        ' '.join(map(str,key+(v,)))+'\n' for key,v in data.items())


def run():
    if not __debug__:
        raise SystemExit('Use Python without -O or PYTHONOPTIMIZE')
    data = inputs()
    with TemporaryDirectory() as folder:
        exe = Path(folder)/'oct60energy'
        execute([os.environ.get('CXX','c++'),'-std=c++17','-O3',
                 str(source.with_suffix('.cc')),'-o',str(exe)],check=True)
        result = execute([str(exe)],input=data,text=True,stdout=PIPE,check=True)
    assert result.stdout.split()==['200','384000','384000','6536','46']
    print('Conductor 60, class 1791. All seven signs agree, at most 6536 tuples in 46 orders.')


if __name__=='__main__':
    run()
