"""A second direction at conductor twenty."""
from fractions import Fraction as F
from pathlib import Path
from subprocess import run as execute, PIPE
from tempfile import TemporaryDirectory
import os

from oct60base import root_bounds, tiny
from oct60half import lower
import oct60energy

def certificates():
    g=F(794,1000)
    eps=F(11,100)
    a,b=root_bounds(F(5))
    assert root_bounds((5+b)/10)[1]-eps*root_bounds((5-b)/10)[0]<g
    assert root_bounds((5-a)/10)[1]+eps*root_bounds((5+b)/10)[1]<g
    assert (1+eps+(1-eps)*F(14,1000))**2 < 2*g*g
    assert 2*root_bounds((1+eps*eps)/5)[1] < g*F(6,5)

    k=tuple(F(n,16) for n in (16,16,16,8,16,0,0,16,16,-16,0,-16))
    def test(x,y,c,t,u,first=False):
        z=0 if first else eps
        A=[-v*v for v in u]
        B=[2*v+c*(1,-1,z,-z,-1,1,-z,z)[i] for i,v in enumerate(u,1)]
        bound=F(851,1000) if first else g
        return lower(k,(x,y,0),A,B,t)-abs(c)*bound*root_bounds(F(1,20))[1]
    l=F(1217,10000)
    assert test(F(3,2),F(3,8),-F(1,8),1,(0,)*7,True)>l+tiny
    rows=(
        (1332,62,164,98,151,53,98,105,2316,1323,-334),
        (1029,62,156,99,155,55,99,102,1857,1152,-276),
        (463,62,144,101,157,59,101,98,977,859,-180))
    for r,row in zip((F(127,1000),F(1324,10000),F(1,7)),rows):
        t,*a=(F(i,100) for i in row)
        x,y,c=a[7:]
        bound=test(x,y,c,t,a[:7])
        for u in (l,r):
            assert bound>7-30*u-12*root_bounds(u*(1-6*u))[0]+t*u+F(1,500)
        l=r

def run():
    if not __debug__:
        raise SystemExit('Use Python without -O or PYTHONOPTIMIZE')
    certificates()
    data=oct60energy.inputs()
    source=Path(__file__).resolve().with_suffix('.cc')
    with TemporaryDirectory() as folder:
        exe=Path(folder)/'oct60direction'
        execute([os.environ.get('CXX','c++'),'-std=c++17','-O3',
                 str(source),'-o',str(exe)],check=True)
        result=execute([str(exe)],input=data,text=True,stdout=PIPE,check=True)
    assert result.stdout.splitlines()[-1]=='Direction 106 1820 42'
    print('Conductor 60, class 1791. A second direction leaves 1820 tuples in 42 orders.')

if __name__=='__main__':
    run()
