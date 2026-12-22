"""An angular restriction from pure support at conductor twenty."""
from fractions import Fraction as F
from pathlib import Path
from subprocess import run as execute, PIPE
from tempfile import TemporaryDirectory
import os

from oct60base import root_bounds, tiny
from oct60half import lower
import oct60energy

def certificates():
    g=F(92,100)
    e,w=F(851,1000),F(954,1000)
    assert (5+root_bounds(F(5))[1])/10<e*e
    phi=(1+root_bounds(F(5))[0])/2
    assert 1/phi**9 < F(14,1000)
    assert (3+F(14,1000))**2 < 10*w*w
    assert 2*g*root_bounds(F(1,5))[1]<w*w
    assert 3*e*e+5*w*w<8*g*g

    k=tuple(F(n,16) for n in (8,16,16,8,16,8,0,0,16,-16,0,-16))
    def test(x,y,c,t,a):
        A=[-v*v for v in a]
        B=[2*v+c*(1,-1,0,0,-1,1,0,0)[i] for i,v in enumerate(a,1)]
        return lower(k,(x,y,0),A,B,t)-abs(c)*g*root_bounds(F(1,20))[1]
    l=F(1,8)
    assert test(F(3,2),F(3,8),-F(1,8),1,(0,)*7)>l+tiny
    t=F(706,100)
    a=[F(i,100) for i in (73,92,77,168,56,136,122)]
    bound=test(F(1317,100),F(827,100),-F(152,100),t,a)
    for u in (l,F(1,7)):
        assert bound>7-30*u-12*root_bounds(u*(1-6*u))[0]+t*u+F(1,200)

def run():
    if not __debug__:
        raise SystemExit('Use Python without -O or PYTHONOPTIMIZE')
    certificates()
    data=oct60energy.inputs()
    source=Path(__file__).resolve().with_suffix('.cc')
    with TemporaryDirectory() as folder:
        exe=Path(folder)/'oct60eighth'
        execute([os.environ.get('CXX','c++'),'-std=c++17','-O3',
                 str(source),'-o',str(exe)],check=True)
        result=execute([str(exe)],input=data,text=True,stdout=PIPE,check=True)
    assert result.stdout.splitlines()[-1]=='Eighth 160 1926 42'
    print('Conductor 60, class 1791. Pure support at twenty leaves 1926 tuples in 42 orders.')

if __name__=='__main__':
    run()
