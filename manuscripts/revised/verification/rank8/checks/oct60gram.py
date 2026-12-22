"""Conductor 60, integral rotations and the local Gram calculation at h=12."""
from fractions import Fraction as F
from pathlib import Path
from subprocess import run as execute, PIPE
from tempfile import TemporaryDirectory
import os

from oct60base import algebra, units, norm, root_bounds, transform, zero, tiny
from oct60half import lower as fixed_three

source = Path(__file__).resolve()
scale = 8192
precision = 10**9
weights = ((11,2,3),(1,1,0),(3,0,1),(0,1,0),(5,2,1),(3,2,1),
           (4,0,1),(9,5,4),(3,1,2),(2,0,1),(1,0,0),(0,1,1),
           (3,1,1),(16,5,4),(68,58,10))


def linear(f,a,b,c):
    """Coefficients in the direct inversion test, rounded outwards."""
    a,b,c = map(F,(a,b,c))
    def upper(x,d):
        u = x*root_bounds(F(1,d))[1]
        return -((-u*precision)//1)
    def L(t):
        choices = (1,) if f==2 else (1,-F(1,3))
        return max(abs(j*(t*a-b)-t*c) for j in choices)
    vector = [((a+b-c/7-8*tiny)*precision)//1]
    for x in (1,-F(1,2)):
        vector.append(upper(2*max(norm(a*x,b),3*abs(c*x)/2),15))
    vector.extend((upper(2*b,15),upper(L(1),5),upper(L(-F(1,2)),5),upper(b,5)))
    for d in (12,20,60):
        cap = 2*norm(a,c) if d==20 else max(a,3*c/2)
        vector.extend((upper(cap,d),upper(4*b if d==20 else 2*b,d)))
    assert len(vector)==13 and max(map(abs,vector))<=200*precision
    return tuple(vector)


def bound(f,k,args,A=zero,B=zero,t=0):
    result = fixed_three(k,args,A,B,t)
    if f==2:
        return result
    x,y,h = args
    a = transform(x,A,2,0)[0]
    b = transform(y,B,2,0)[0]
    T,r = k[1],k[6]
    def extra(u):
        regular = abs(u*a-b-u*(h+t))
        other = abs((-u*a+b)/3-u*(h+t))
        return max(0,other-regular)
    diff = ((2*r+T)*extra(1)+2*(T-r)*extra(-F(1,2)))/3
    return result-diff*root_bounds(F(1,5))[1]/8


def energy():
    lines = iter(source.with_suffix('.txt').read_text().splitlines())
    def read(n):
        a = tuple(map(F,next(lines).split()))
        assert len(a)==n
        return a
    def cut(A=zero,B=zero,t=0):
        return bound(f,k,read(3),A,B,t)
    keys = set()
    for _ in range(16):
        f,*a = read(13)
        k = tuple(x/16 for x in a)
        assert f in (1,2) and all(x.denominator==1 for x in a)
        keys.add((int(f),)+tuple(int(x*scale) for x in k))
        l, = read(1)
        assert 0<l<F(1,7) and cut(t=1)>l+tiny
        m,M = read(7),read(7)
        for j in range(7):
            assert m[j]<M[j]
            e = tuple(F(int(i==j)) for i in range(7))
            assert cut([-m[j]*x for x in e],e)>0
            assert cut([M[j]*x for x in e],[-x for x in e])>0
        secant = cut([a*b for a,b in zip(m,M)],[-a-b for a,b in zip(m,M)])
        assert secant>-3
        assert 8-(root_bounds(6*(1-l))[1]-root_bounds(l)[0])**2>F('3.9')+tiny
        t,*v = read(8)
        assert 0<t<100
        bound0 = max(1+t/7,7-30*l-12*root_bounds(l*(1-6*l))[0]+t*l)
        assert cut([-x*x for x in v],[2*x for x in v],t)>bound0+F(1,20)
    assert not list(lines) and len(keys)==16
    return sorted(keys)


def inputs():
    keep = algebra()
    keys = energy()
    data = list(units)+[(i,)+v for i,v in keep.items()]
    data.append((len(weights),))
    data.extend(linear(f,*w) for f in (1,2) for w in weights)
    data.append((len(keys),))
    data.extend(keys)
    return ''.join(' '.join(map(str,row))+'\n' for row in data)


def run():
    if not __debug__:
        raise SystemExit('Use Python without -O or PYTHONOPTIMIZE')
    text = inputs()
    with TemporaryDirectory() as folder:
        binary = Path(folder)/'oct60gram'
        execute([os.environ.get('CXX','c++'),'-O3','-std=c++17',
                 str(source.with_suffix('.cc')),'-o',str(binary)],check=True)
        reply = execute([str(binary)],input=text,stdout=PIPE,check=True,text=True)
    counts = tuple(map(int,reply.stdout.split()))
    assert counts==(22947,22387,69196,6751,7473,868,1360,168,68,1231,2288,0,1490,0)
    print('Conductor 60, h=12: 490 orders, 7473 tuples, 16 energy tests.')
    print('The last 1490 tuples all fail the local residue tests.')


if __name__=='__main__':
    run()
