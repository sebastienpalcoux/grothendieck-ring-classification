"""Two tangent tests after separation at five in conductor sixty."""
from fractions import Fraction as F
from pathlib import Path
from subprocess import run as execute, PIPE
from tempfile import TemporaryDirectory
import os

from oct60base import root_bounds, tiny
from oct60half import lower
import oct60energy

def certificates():
    # Profiles at scale 16. The first row of each test gives l, x, c
    # at scale 1000. The second gives t, theta, x, y, c at scale 10.
    rows=(
        ((16,16,8,8,8,8,0,16,16,0,0,0),
         (130,2240,-180),(43,15,9,9,7,7,13,13,126,29,-14)),
        ((8,16,16,8,16,8,0,0,16,-16,0,-16),
         (125,1440,-60),(70,8,11,8,15,4,14,12,124,56,-8)))
    for profile,first,last in rows:
        k=tuple(F(v,16) for v in profile)
        def test(x,y,c,t,a):
            A=[-b*b+(-1)**(i//2)*c for i,b in enumerate(a,1)]
            B=[2*b for b in a]
            return lower(k,(x,y,0),A,B,t)-abs(c)*20*root_bounds(F(1,5))[1]/57
        l,x,c=(F(v,1000) for v in first)
        assert test(x,0,c,1,(0,)*7)>l+tiny
        t,*a=(F(v,10) for v in last)
        x,y,c=a[7:]
        bound=test(x,y,c,t,a[:7])
        for u in (l,F(1,7)):
            assert bound>7-30*u-12*root_bounds(u*(1-6*u))[0]+t*u+F(1,200)

def run():
    if not __debug__:
        raise SystemExit('Use Python without -O or PYTHONOPTIMIZE')
    certificates()
    data=oct60energy.inputs()
    source=Path(__file__).resolve().with_suffix('.cc')
    with TemporaryDirectory() as folder:
        exe=Path(folder)/'oct60separate'
        execute([os.environ.get('CXX','c++'),'-std=c++17','-O3',
                 str(source),'-o',str(exe)],check=True)
        result=execute([str(exe)],input=data,text=True,stdout=PIPE,check=True)
    assert result.stdout.splitlines()[-1]=='Separation 618 176 2086 43'
    print('Conductor 60, class 1791. The two separation tests leave 2086 tuples in 43 orders.')

if __name__=='__main__':
    run()
