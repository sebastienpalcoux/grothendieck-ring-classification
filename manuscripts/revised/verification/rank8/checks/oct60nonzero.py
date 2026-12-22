"""Simultaneous vanishing tests for the modes of conductors twelve and twenty."""
from pathlib import Path
from subprocess import run as execute, PIPE
from tempfile import TemporaryDirectory
import os
from oct60base import algebra, units, mul, Y, r, phi
from oct60gram import inputs

source = Path(__file__).resolve()
one = (1,0,0,0,0,0,0,0)
def plus(*terms):
    return tuple(map(sum,zip(*terms)))

def power(v,n):
    z=one
    for _ in range(n):
        z=mul(z,v)
    return z

def data():
    e=algebra()[1670]
    roots=(phi,plus(one,one,r),
           plus(one,one,one,one,mul(r,plus(phi,phi,tuple(-x for x in one)))),
           units[1],units[2],mul(units[3],units[6]),mul(units[4],units[5]))
    changes=((1,0,0,0,0,0,0),(-1,0,0,1,1,-1,-1),(1,-2,2,-1,1,-1,1),
             (0,1,0,0,0,0,0),(0,0,1,0,0,0,0),(0,0,0,1,0,0,1),(0,0,0,0,1,1,0))
    for a,v in zip(changes,roots):
        y=one
        for u,t in zip(units,a):
            if t>0: y=mul(y,power(u,t))
            if t<0: v=mul(v,power(u,-t))
        assert v==y or v==tuple(-x for x in y)
    # Row lattice of changes, expressed by triangular generators.
    trans=((1,0,0,0,0,0,0),(0,1,0,0,0,0,0),(0,0,1,0,0,0,0),
           (0,0,0,4,0,0,0),(0,0,0,2,2,0,0),(0,0,0,0,1,1,0),(0,0,0,1,0,0,1))
    def det(M):
        if not M:return 1
        return sum((-1)**i*t*det(tuple(x[:i]+x[i+1:]for x in M[1:]))
                   for i,t in enumerate(M[0]) if t)
    assert abs(det(changes))==abs(det(trans))==8
    for row in changes:
        for w in reversed(trans):
            i=max(j for j,t in enumerate(w)if t)
            assert row[i]%w[i]==0
            row=tuple(x-row[i]//w[i]*y for x,y in zip(row,w))
        assert row==(0,)*7
    bases=[mul(mul(e,power(Y,2*i)),mul(power(units[3],2*j),power(units[4],2*k)))
           for i in range(2)for j in range(4)for k in range(2)]
    # Exact integral coefficients for each of the three linear trace tests.
    I=[(0,)*j+(1,)+(0,)*(7-j)for j in range(8)]
    tr=[sum(mul(a,b)[i] for i,b in enumerate(I)) for a in I]
    def trace(a):
        return sum(x*y for x,y in zip(a,tr))
    forms=[tuple(trace(mul(mul(a,b),c))for c in I)
           for a in (r,Y,mul(phi,Y))for b in bases]
    rows=bases+list(roots)+[r,Y,tuple(tr)]+forms
    return inputs()+''.join(' '.join(map(str,row))+'\n' for row in rows)

def run():
    if not __debug__:
        raise SystemExit('Use Python without -O or PYTHONOPTIMIZE')
    with TemporaryDirectory() as folder:
        exe=Path(folder)/'oct60nonzero'
        execute([os.environ.get('CXX','c++'),'-O3','-std=c++17',
                 str(source.with_suffix('.cc')),'-o',str(exe)],check=True)
        reply=execute([str(exe)],input=data(),text=True,stdout=PIPE,check=True)
    assert [tuple(map(int,r.split()))for r in reply.stdout.splitlines()]==[
        (4, 512, 0),
        (5, 512, 285),
        (6, 512, 216),
        (11, 1024, 166),
        (45, 1024, 400),
        (59, 1024, 969),
        (65, 1024, 128),
        (128, 92160),
        (31, 127072, 7680),
        (11, 2622376, 8960),
        (5, 39335640, 224000),
        (61, 2105592, 3840),
        (3, 942600, 3840),
        (241, 35310, 0),
        (32, 3696, 0),
        (181, 36980, 0),
        (19, 3924, 0),
        (9, 10656, 0),
        (2161, 7092, 0),
        (541, 3408, 0),
        (27, 3408, 0),
        (8641, 0, 0),
    ]
    print("Conductor 60, class 1670. All Fourier modes are nonzero. At most six orders, 2164 tuples.")

if __name__=="__main__":
    run()
