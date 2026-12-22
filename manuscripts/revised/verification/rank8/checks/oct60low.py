"""The unit test and three dyadic layers at conductor 60."""
from fractions import Fraction as F
import os
from pathlib import Path
from subprocess import run as execute, PIPE
from tempfile import TemporaryDirectory

from oct60base import algebra, units, norm, root_bounds, transform, zero, tiny

source = Path(__file__).resolve()


def lower(k,weights,A=zero,B=zero,t=0):
    x,y,h = map(F,weights)
    assert h>=0 and max(map(abs,weights))<10000
    g = h+t
    f,r,s,u,v,i,j,l,w,z,q = (k[0],)+tuple(F(a,8) for a in k[1:])
    total = sum(A)+sum(B)+t+x+y-h/7
    def odd(a,b,L,M):
        assert a>=0 and b>=0 and a+b<=1
        return a*L+b*M+(1-a-b)*max(L,M)
    def even(r,u,L,M,N):
        T = (1+u)/2
        assert max(r,-2*r,u)<=T<=1
        return ((2*r+T)*L+2*(T-r)*M)/3+(T-u)*N
    for d,m,n,b in ((12,0,1,1),(15,1,0,2),(20,1,1,2),(5,2,0,1),(60,2,1,1)):
        a,c = transform(x,A,m,n)
        t0,t1 = transform(y,B,m,n)
        if d in (12,60):
            p0,p1 = (i,w) if d==12 else (l,q)
            J = odd(p0,p1,max(abs(a),3*abs(g)/2),2*abs(t0))
        elif d==15:
            def L(e):
                return max(norm(e*a+t1,e*c-t0),3*abs(e*g)/2)
            J = even(r,u,L(1),L(F(-1,2)),norm(t0,t1))
        elif d==20:
            J = odd(j,z,max(norm(a,c+g),norm(-a/3,-c/3+g)),2*norm(t0,t1))
        else:
            def L(e):
                S = e*a-t0
                return abs(S-e*g) if f==2 else max(abs(S-e*g),abs(-S/3-e*g))
            J = even(s,v,L(1),L(F(-1,2)),abs(t0))
        total -= b*J*root_bounds(F(1,d))[1]
    return total/8-tiny


def energy(left):
    lines = iter(source.with_suffix('.txt').read_text().splitlines())
    def read(n):
        s = tuple(map(F,next(lines).split()))
        assert len(s)==n
        return s
    def cut(A=zero,B=zero,t=0):
        return lower(k,read(3),A,B,t)
    for _ in range(2):
        k = tuple(map(int,next(lines).split()))
        left.remove(k)
        l, = read(1)
        assert 0<l<F(1,7) and cut(t=1)>l+tiny
        m,M = read(7),read(7)
        for j in range(7):
            assert m[j]<M[j]
            e = tuple(F(int(i==j)) for i in range(7))
            assert cut([-m[j]*a for a in e],e)>0
            assert cut([M[j]*a for a in e],[-a for a in e])>0
        assert cut([a*b for a,b in zip(m,M)],
                   [-a-b for a,b in zip(m,M)])>-F(16,5)
        assert 8-(root_bounds(6*(1-l))[1]-root_bounds(l)[0])**2>4+tiny
        t,*a = read(8)
        assert 0<t<100
        assert cut([-v*v for v in a],[2*v for v in a],t)>3
        assert max(1+t/7,7-30*l-12*root_bounds(l*(1-6*l))[0]+t*l)<F(29,10)
    assert not left and not list(lines)


def run():
    if not __debug__:
        raise SystemExit('Use Python without -O or PYTHONOPTIMIZE')
    keep = algebra()
    text = ''.join(' '.join(map(str,row))+'\n' for row in
                   units+tuple((i,)+v for i,v in keep.items()))
    with TemporaryDirectory() as folder:
        binary = Path(folder)/'oct60low'
        execute([os.environ.get('CXX','c++'),'-O3','-std=c++17',
                 str(source.with_suffix('.cc')),'-o',str(binary)],check=True)
        reply = execute([str(binary)],input=text,stdout=PIPE,check=True,text=True)
    data = iter(reply.stdout.splitlines())
    tests = ((11,2,3),(1,1,0),(3,0,1),(0,1,0),(5,2,1),(3,2,1))
    for h,n,total,passed in ((8,50,298,130),(10,11,212,112),(24,28,245700,0)):
        header = list(map(int,next(data).split()))
        assert header[:4]==[h,n,total,passed]
        rows = {tuple(map(int,next(data).split())) for i in range(header[-1])}
        assert len(rows)==header[-1]
        left = {k for k in rows if max(lower(k,w) for w in tests)<=0}
        print('Conductor 60, h =',h,':',header[2:],'and',len(left),'energy tests')
        if h==8:
            energy(left)
        else:
            assert not left
    assert not list(data)


if __name__=='__main__':
    run()
