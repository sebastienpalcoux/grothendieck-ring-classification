"""The two remaining orders H(a,b) at conductor 60."""
from fractions import Fraction as F
from pathlib import Path
from subprocess import run as execute, PIPE
from tempfile import TemporaryDirectory
import os

from oct60base import (algebra, units, mul, roots, signature, phi, r, Y,
                       zero, tiny, root_bounds)
from oct60gram import weights, linear
from oct60half import lower

source = Path(__file__).resolve()
eta = (1, -1, -1, 1, 1, -1, -1)
cuts = tuple(tuple(map(F,w)) for w in ((12,5,2,5),(4,2,0,2),(4,1,2,1)))


def inputs():
    # Codes in the order u_1,...,u_7,s,Y, with no sign bit.
    intervals = list(roots())
    target = signature(mul(r, (-5,)+tuple(2*t for t in phi[1:])), intervals)
    assert target not in (0, 255)
    for code in (263, 511):
        x = (1,)
        for j, u in enumerate(units+(r, Y)):
            if code >> j & 1:
                x = mul(x, u)
        t = signature(x, intervals)
        if code == 263:
            assert t in (target, 255^target)
        else:
            assert t in (0, 255)
    keep = algebra()
    odd(keep[1791])
    data = list(units)+[(i,)+v for i,v in keep.items()]
    data.append((len(weights),))
    data.extend(linear(f,*w) for f in (1,2) for w in weights)
    data.append((0,))
    return ''.join(' '.join(map(str,row))+'\n' for row in data)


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


def bound(k, args, A=zero, B=zero, t=0):
    # -y_5 - b p_5 <= lim.
    x,y,h,e = args[:4]
    assert e>=0 and k[6] in (F(-1,2),F(1,2))
    b = 2 if k[6]>0 else 0
    u = k[4]
    lim = (F(40,57)*root_bounds(F(1,5))[1] if b
           else root_bounds(u/15)[1])
    adj = [-e*b*s for s in (1,)+eta]
    loss = e*lim
    if len(args)>4:
        c,d,v,m,n = args[4:]
        assert 0 <= u <= F(1,2)  # monotonicity of the plane cost on dominated profiles
        assert v>=0 and k[0]==k[5]==F(3,4) and b
        g = max(abs(m),abs(n))
        f = u if special(k) else root_bounds(u*(1-u))[1]
        loss += root_bounds(((3*c-m)**2+(3*d-n)**2+8*(m*m+n*n))/240)[1]
        loss += root_bounds((u*u*v*v+2*u*v*g*f+g*g*u)/60)[1]
        for i in range(8):
            adj[i] += (-c,d,c,-d)[i//2]-v*(-1)**(i//2+i%2)
    a = [z+q/8 for z,q in zip(A,adj[1:])]
    c = [z-e*s/8 for z,s in zip(B,eta)]
    return lower(k,(x+adj[0]/8,y-e/8,h),a,c,t) - loss/8


def special(k):
    return (k[2:5]==(F(3,4),F(3,4),F(1,4))
            and k[9:]==(F(-1,2),F(-1,2),F(1,2)))


def dominates(i,j):
    return (not special(i) and i[:2]==j[:2] and i[5:9]==j[5:9] and
            all(i[u]>=j[u] and i[u]+i[u+7]>=j[u]+j[u+7] for u in (2,3,4)))


def energy(keys):
    left = {k for k in keys if max(bound(k,w) for w in cuts)<=0}
    assert len(left)==31 and all(k[6]>0 for k in left)
    last = {k for k in left if not any(i!=k and dominates(i,k) for i in left)}
    assert len(last)==13
    lines = iter(source.with_suffix('.txt').read_text().splitlines())
    def read(*lengths):
        a = tuple(map(F,next(lines).split()))
        assert len(a) in lengths
        return a
    def cut(A=zero,B=zero,t=0):
        return bound(k,read(4,9),A,B,t)
    for _ in range(13):
        k = tuple(x/1024 for x in read(12))
        last.remove(k)
        l, = read(1)
        assert 0<l<F(1,7) and cut(t=1)>l+tiny
        m,M = read(7),read(7)
        for j in range(7):
            assert m[j]<M[j]
            e = tuple(F(int(i==j)) for i in range(7))
            assert cut([-m[j]*a for a in e],e)>0
            assert cut([M[j]*a for a in e],[-x for x in e])>0
        assert cut([a*b for a,b in zip(m,M)],
                   [-a-b for a,b in zip(m,M)])>-2
        assert 8-(root_bounds(6*(1-l))[1]-root_bounds(l)[0])**2>4+tiny
        t,*v = read(8)
        assert 0<t<100
        target = max(1+t/7,7-30*l-12*root_bounds(l*(1-6*l))[0]+t*l)
        assert cut([-x*x for x in v],[2*x for x in v],t)>target+F(1,250)
    assert not last and not list(lines)


def check(text):
    data = iter(text.splitlines())
    def row():
        return tuple(map(int, next(data).split()))
    assert row()==(0,58240,58240,2932160,173232,6570544,1932912,252416,13088)
    assert row()==(1464,24,17,160,1076)
    assert row()==(24,0,14040,0,0,13968,58032,30024,9680,4288,0,0,0,0,0)
    assert row()==(433,)
    keys = {tuple(F(q,1024) for q in row()) for _ in range(433)}
    assert len(keys)==433 and all(len(k)==12 for k in keys)
    assert row()==(1,55040,55040,5026560,225936,9488272,2956912,220928,6400)
    assert row()==(1584,28,21,211,1417)
    assert row()==(6,8640,0,0,0,0,8640,0,0,0,0,0,0,0,0)
    assert not list(data)
    energy(keys)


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
    print('Conductor 60, H(0,1) and H(1,0): 433 patterns, 13 energy tests.')


if __name__ == '__main__':
    run()
