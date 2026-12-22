"""Signed orbits in the geometric block at three, conductor 60."""
from pathlib import Path
from subprocess import run as execute, PIPE
from tempfile import TemporaryDirectory
import os

from oct60base import algebra, units, roots, signature, mul, r, phi, Y

source = Path(__file__).resolve()

def primitive():
    intervals = list(roots())
    t = (-5,) + tuple(2*a for a in phi[1:])
    sig = signature(t,intervals)
    for i in range(256):
        a = (1,)
        for j,v in enumerate(units+(Y,)):
            if i>>j&1:
                a = mul(a,v)
        # The unit part at three is nonsquare.
        b = (1,)
        for _ in range(40):
            b = tuple(t%3 for t in mul(b,a,(-1,0,1,0,1)))
        if b!=(2,0,0,0):
            continue
        a = mul(a,r)
        if signature(a,intervals) in (0,255,sig,255^sig):
            continue
        yield a


def inputs():
    codes=algebra()
    data=list(units)+[(i,)+v for i,v in codes.items()]
    cls=list(primitive())
    data.extend([(len(cls),)]+cls)
    return ''.join(' '.join(map(str,row))+'\n' for row in data)


def run():
    if not __debug__:
        raise SystemExit('Use Python without -O or PYTHONOPTIMIZE')
    text=inputs()
    with TemporaryDirectory() as folder:
        binary=Path(folder)/'oct60gain'
        execute([os.environ.get('CXX','c++'),'-O3','-std=c++17',
                 str(source.with_suffix('.cc')),'-o',str(binary)],check=True)
        reply=execute([str(binary)],input=text,stdout=PIPE,check=True,text=True)
    counts=tuple(map(int,reply.stdout.split()))
    assert counts==(64,31744,77,24,0,51,304,8,0,0,12,66)
    print('Conductor 60, class 1791, signed orbits at three.')
    print('Excluded 304 of 379 orders at h=16 and 66 of 78 at h=20.')


if __name__=='__main__':
    run()
