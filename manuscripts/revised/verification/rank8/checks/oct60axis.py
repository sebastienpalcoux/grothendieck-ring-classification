"""Five spectra with a vanishing Weyl entry on the pair of conductor twenty."""
from fractions import Fraction as F
from pathlib import Path
from oct60base import norm, root_bounds, transform, zero, tiny


def lower(iso,r,u,weights,A=zero,B=zero,t=0):
    x,y,h,*extra = weights
    assert h>=0 and max(map(abs,weights))<10000
    g = h+t
    total = sum(A)+sum(B)+t+x+y-h/7
    for d,m,n,k in ((12,0,1,1),(15,1,0,2),(20,1,1,2),(5,2,0,1),(60,2,1,1)):
        a,c = transform(x,A,m,n)
        b,z = transform(y,B,m,n)
        if d in (12,60):
            J = 2*abs(b) if d==iso else max(abs(a),3*abs(g)/2)
        elif d==15:
            hi = max(3*abs(g)/2,norm(a+z,c-b))
            lo = max(3*abs(g)/4,norm(z-a/2,-b-c/2))
            J = ((1+2*r)*hi+2*(1-r)*lo)/3
        elif d==20:
            J = u*max(norm(a,c+g),norm(-a/3,-c/3+g))+2*(1-u)*norm(b,z)
        elif extra:
            j, = extra
            assert j>=0
            J = (abs(a-b-g)+abs(a+2*b-g-3*j))/3+j/5
        else:
            J = b
        total -= k*J*root_bounds(F(1,d))[int(J>=0)]
    return total/8-tiny


def run():
    if not __debug__:
        raise SystemExit('Use Python without -O or PYTHONOPTIMIZE')
    lines = iter(Path(__file__).with_suffix('.txt').read_text().splitlines())
    def read(n):
        s = tuple(map(F,next(lines).split()))
        assert len(s)==n
        return s
    def cut(A=zero,B=zero,t=0):
        return lower(iso,r,u,read(width),A,B,t)
    def intervals():
        m,M = read(7),read(7)
        for j in range(7):
            assert m[j]<M[j]
            e = tuple(F(int(i==j)) for i in range(7))
            assert cut([-m[j]*a for a in e],e)>0
            assert cut([M[j]*a for a in e],[-a for a in e])>0
        return m,M
    iso = 60
    for r,u,width in ((1,F(1,2),4),(1,F(1,2),3),(0,1,3)):
        l, = read(1)
        assert F('.106')<=l<F(1,7) and cut(t=1)>l+tiny
        m,M = intervals()
        assert cut([a*b for a,b in zip(m,M)],[-a-b for a,b in zip(m,M)])>-F('2.3')
        assert 8-(root_bounds(6*(1-l))[1]-root_bounds(l)[0])**2>4+tiny
        t,*v = read(8)
        assert 0<t<100
        cap = max(1+t/7,7-30*l-12*root_bounds(l*(1-6*l))[0]+t*l)
        assert cut([-a*a for a in v],[2*a for a in v],t)>cap+F('.1')
    r,u,width = 1,1,3
    l = F('.077')
    for iso in (60,12):
        assert cut(t=1)>l+tiny
        m,M = intervals()
        for sign,cap in ((1,F('4.42')),(0,F('.32'))):
            indices = [int((i//2)%2==sign) for i in range(1,8)]
            assert cut([q*a*b for q,a,b in zip(indices,m,M)],
                       [-q*(a+b) for q,a,b in zip(indices,m,M)])>-cap
        v = read(7)
        assert all(not v[i-1] for i in (1,4,5))
        assert cut([-a*a for a in v],[2*a for a in v])>F('1.34')
    assert 8-(root_bounds(6*(1-l))[1]-root_bounds(l)[0])**2>F('3.5')+tiny
    assert 7-30*l-12*root_bounds(l*(1-6*l))[0]<F('2.4')-tiny
    assert not list(lines)
    print('Conductor 60, vanishing entry at twenty: all five energy tests verified.')


if __name__=='__main__':
    run()
