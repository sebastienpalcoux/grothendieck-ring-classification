"""The two remaining orders H(a,b) at conductor 60."""
from fractions import Fraction as F
from pathlib import Path
from subprocess import run as execute, PIPE
from tempfile import TemporaryDirectory
import os

from oct60base import algebra, units, mul, r, Y, root_bounds

source = Path(__file__).resolve()


def inputs():
    keep = algebra()
    odd(keep[1791])
    data = list(units)+[(i,)+v for i,v in keep.items()]
    return ''.join(' '.join(map(str,row))+'\n' for row in data) + source.with_suffix('.txt').read_text(encoding='ascii')


def odd(q):
    # Absolute scalar divisibility test on U_h modulo l.
    def power(a,n,l,f=None):
        def product(a,b):
            v = mul(a,b) if f is None else mul(a,b,f)
            return tuple(t%l for t in v)
        out = (1,)
        while n:
            if n&1:
                out = product(out,a)
            a = product(a,a)
            n //= 2
        return out
    a = (1,)
    for u in units[:3]:
        a = mul(a,u)
    b = (1,)
    for u in units+(r,):
        b = mul(b,u)
    # Unit part after dividing by Y, five-adic residue x^2=3.
    assert power(a,12,5,(-3,0,1))==(1,0)
    assert power(b,12,5,(-3,0,1))==(4,0)
    for l,f in ((7,4),(11,2),(13,4),(17,4)):
        order = l**f-1
        N = order & -order
        m = order//N
        def prod(x,y):
            return tuple(t%l for t in mul(x,y))
        for sign in (-1,1):
            # x^h=2cos(37*pi/30) or its negative.
            x = (0,7*sign,0,-14*sign,0,7*sign,0,-sign)
            def ratio(u):
                v = (0,)
                for c in reversed(u):
                    v = prod(v,x)
                    v = ((v[0]+c)%l,)+v[1:]
                z = prod(v,power(u,order-1,l))
                return power(z,m,l)
            values = {ratio(q)}
            for u in units+(Y,):
                v = power(ratio(u),2,l)
                for _ in range(N.bit_length()-1):
                    values |= {prod(z,v) for z in values}
                    v = prod(v,v)
            assert all(any(z[1:]) or z[0] not in (1,l-1) for z in values)


def check(text):
    rows = [tuple(map(int,line.split())) for line in text.splitlines()]
    assert rows == [(0,32,264,19,5208,58240,16000),
                    (1,32,264,19,5208,96320,22400)]
    def R(a,b=1):
        return root_bounds(F(a,b))[1]
    assert ((5*R(1,3)+R(2,15))/3+R(1,5)+2*R(1,12)+
             3*R(1,20)+F(3,2)*R(1,60)) < F(298,100)


def run():
    if not __debug__:
        raise SystemExit('Use Python without -O or PYTHONOPTIMIZE')
    text = inputs()
    with TemporaryDirectory() as folder:
        binary = Path(folder)/'oct60cross'
        execute([os.environ.get('CXX','c++'),'-O3','-std=c++17',
                 str(source.with_suffix('.cc')),'-o',str(binary)],check=True)
        reply = execute([str(binary)],input=text,stdout=PIPE,check=True,text=True)
    check(reply.stdout)
    print('Conductor 60, H(0,1) and H(1,0): three moments, 5208 grid points per order.')


if __name__ == '__main__':
    run()
