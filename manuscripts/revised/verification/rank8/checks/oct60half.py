"""The isolated sign mode and the fourth rotation at conductor 60."""
from fractions import Fraction as F
import os
from pathlib import Path
from subprocess import run as execute, PIPE
from tempfile import TemporaryDirectory

from oct60base import algebra, units, norm, root_bounds, transform, zero, tiny
from oct60low import lower as initial

source = Path(__file__).resolve()


def lower(k,weights,A=zero,B=zero,t=0):
    x,y,h = map(F,weights)
    assert h>=0 and max(map(abs,weights))<10000
    g = h+t
    T,U,i,j,l,r,s,u,v,w,z,q = k
    total = sum(A)+sum(B)+t+x+y-h/7
    def even(t,r,u,L,M,N):
        assert max(r,-2*r,u)<=t<=1
        return ((2*r+t)*L+2*(t-r)*M)/3+(t-u)*N
    for d,m,n,b in ((12,0,1,1),(15,1,0,2),(20,1,1,2),(5,2,0,1),(60,2,1,1)):
        a,c = transform(x,A,m,n)
        t0,t1 = transform(y,B,m,n)
        if d in (12,60):
            p0,p1 = (i,i+w) if d==12 else (l,l+q)
            J = p0*max(abs(a),3*abs(g)/2)+2*p1*abs(t0)
        elif d==15:
            def L(e):
                return max(norm(e*a+t1,e*c-t0),3*abs(e*g)/2)
            J = even(T,r,u,L(1),L(F(-1,2)),norm(t0,t1))
        elif d==20:
            J = j*max(norm(a,c+g),norm(-a/3,-c/3+g))+2*(j+z)*norm(t0,t1)
        else:
            def L(e):
                return abs(e*(a-g)-t0)
            J = even(U,s,v,L(1),L(F(-1,2)),abs(t0))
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
    for _ in range(6):
        k = tuple(a/16 for a in read(12))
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
                   [-a-b for a,b in zip(m,M)])>-F(7,2)
        assert 8-(root_bounds(6*(1-l))[1]-root_bounds(l)[0])**2>F(21,5)+tiny
        t,*a = read(8)
        assert 0<t<100
        bound = max(1+t/7,7-30*l-12*root_bounds(l*(1-6*l))[0]+t*l)
        assert cut([-v*v for v in a],[2*v for v in a],t)>bound+F(1,25)
    assert not left and not list(lines)


def run():
    if not __debug__:
        raise SystemExit('Use Python without -O or PYTHONOPTIMIZE')
    keep = algebra()
    text = ''.join(' '.join(map(str,row))+'\n' for row in
                   units+tuple((i,)+v for i,v in keep.items()))
    with TemporaryDirectory() as folder:
        binary = Path(folder)/'oct60half'
        execute([os.environ.get('CXX','c++'),'-O3','-std=c++17',
                 str(source.with_suffix('.cc')),'-o',str(binary)],check=True)
        def patterns(remaining):
            extra = str(len(remaining))+'\n'
            extra += ''.join(' '.join(map(str,u))+'\n' for u in remaining)
            reply = execute([str(binary)],input=text+extra,stdout=PIPE,check=True,text=True)
            data = iter(reply.stdout.splitlines())
            def table(m):
                n = int(next(data))
                S = {tuple(map(int,next(data).split())) for i in range(n)}
                assert len(S)==n and all(len(row)==m for row in S)
                return S
            out = table(11),table(12),table(12)
            assert not list(data)
            return out
        rows,u,v = patterns([])
        assert len(rows)==58 and not u and not v
        tests = ((4,0,1),(9,5,4),(3,1,2))
        live = {k for k in rows if max(initial(k,w) for w in tests)<=0}
        assert len(live)==17
        same,isolated,rest = patterns(sorted(live))
        assert same==rows and not (isolated&rest)
        assert len(isolated)==17 and len(rest)==20
    left = {tuple(F(a,16) for a in k) for k in rest}
    tests = ((2,0,1),(0,1,0))
    left = {k for k in left if max(lower(k,w) for w in tests)<=0}
    assert len(left)==6
    energy(left)
    print('Conductor 60, h=14: 58 patterns, 17 for the fourth rotation.')
    print('37 refined patterns: 17 isolated, 14 direct, 6 energy.')


if __name__=='__main__':
    run()
