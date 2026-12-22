"""The level-three projection of the two real modes at conductor sixty."""
from fractions import Fraction as F
from pathlib import Path

from oct60base import norm, root_bounds, tiny, transform
from oct60twosupport import verify


def bound(D,w,row):
    t,*z=map(F,row.split())
    r=z[:7]
    x,y,l,m,h0,h1,h2,g,*rows=z[7:]
    assert len(rows)==8 and g>=0 and (not w or not g)
    assert max(map(abs,z+[t]))<=100
    v,a=rows[-2:]
    assert min(v,a)>=0
    X,Y=[-i*i for i in r],[2*i for i in r]
    result=x+y+t+sum(X)+sum(Y)
    root=lambda d:root_bounds(F(1,d))[1]
    for i,d in enumerate((12,60)):
        u,k,h=rows[3*i:3*i+3]
        assert k>0
        b=(v if d==D else 0)+a/2
        result-=max(abs(h),k+u*u/(d*k))+b*b/(d*k)
        p,_=transform(x,X,2*i,1)
        zz=t-F((2309,5163)[i],1000)*h
        result-=max(abs(p-2*u),3*abs(zz)/2)*root(d)

    p,_=transform(x,X,2,0)
    q,_=transform(y,Y,2,0)
    result-=(abs(p-q-t)+2*abs(-(p-t)/2-q))*root(5)/3
    p,c=transform(x,X,1,0)
    q,s=transform(y,Y,1,0)
    result-=2*root(15)*(2*max(norm(p+s,c-q),3*abs(t)/2)
                        +max(norm(-p/2+s,-c/2-q),3*abs(t)/4))/3
    p,c=transform(x,X,1,1)
    q,s=transform(y,Y,1,1)
    p-=v+a
    c-=v
    q-=g/2
    s-=g*F(11,200)
    result-=g*F(794,1000)*root(20)
    phases=((1,1),(-F(1,3),1),(0,-F(1,2)),(0,0))
    h=(h0,h1,h2,0)
    cost=F(0)
    for u in (-1,1):
        cost+=max(norm(u*r*j*p+l,u*r*(j*c+a*t)+m)+b
                  for (j,a),b in zip(phases,h) for r in (1,-F(1,7)))/4
        cost+=max(norm(-2*u*r*j*s-l,2*u*r*j*q-m)-b
                  for (j,a),b in zip(phases,h) for r in (1,-F(1,7)))*(1+u*w)/4
    return (result-2*cost*root(20))/8-tiny


def certificates():
    lines=iter(Path(__file__).with_suffix('.txt').read_text().splitlines())
    for key in ((12,1),(60,1),(60,0)):
        *ids,l=next(lines).split()
        assert tuple(map(int,ids))==key
        l=F(l)
        first,last=next(lines),next(lines)
        assert tuple(map(F,first.split()[:8]))==(1,0,0,0,0,0,0,0)
        assert 0<l<F(1,7) and bound(*key,first)>l+tiny
        t=F(last.split()[0])
        a=bound(*key,last)
        for q in (l,F(1,7)):
            assert a>7+(t-30)*q-12*root_bounds(q*(1-6*q))[0]+F(1,50)
    assert not list(lines)


def run():
    if not __debug__:
        raise SystemExit('Run with assertions enabled')
    certificates()
    verify()
    print('Conductor 60, class 1791. The conductor-twenty pair leaves two tuples in one order.')


if __name__=='__main__':
    run()
