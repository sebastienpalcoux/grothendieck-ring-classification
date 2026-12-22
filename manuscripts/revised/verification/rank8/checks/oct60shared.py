"""The disjoint local supports at three and five at conductor sixty."""
from fractions import Fraction as F
from pathlib import Path

from oct60base import norm, root_bounds, tiny, transform
from oct60twosupport import verify


def bound(coupled,row):
    t,*z=map(F,row.split())
    r=z[:7]
    x,y,h0,h1,h2,f,g,*rows=z[7:]
    assert len(rows)==8 and min(f,g)>=0
    assert max(map(abs,z+[t]))<=100
    X,Y=[-i*i for i in r],[2*i for i in r]
    result=x+y+t+sum(X)+sum(Y)
    root=lambda d:root_bounds(F(1,d))[1]
    v,a=rows[-2:]
    assert min(v,a)>=0
    for i,d in enumerate((12,60)):
        p,_=transform(x,X,2*i,1)
        u,k,h=rows[3*i:3*i+3]
        assert k>0
        b=a/2+(v if i==0 else 0)
        scale=F(7,5) if coupled and i==0 else 1
        result-=max(abs(h),scale*k+u*u/(d*k))+b*b/(d*k)
        p-=2*u
        if coupled and i==0:
            p-=F(2771,1000)*k
        zz=t-F((2309,5163)[i],1000)*h
        result-=max(abs(p),3*abs(zz)/2)*root(d)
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
    q-=(f+g)/2
    s-=g*F(11,200)
    result-=(f*(F(851,1000) if coupled else F(2,3))+g*F(794,1000))*root(20)
    phases=((1,1),(-F(1,3),1),(0,-F(1,2)),(0,0))
    h=(h0,h1,h2,0)
    cost=max(norm(j*p,j*c+a*t)+b for (j,a),b in zip(phases,h))/2
    cost+=max(2*abs(j)*norm(s,q)-b for (j,_),b in zip(phases,h))/2
    return (result-2*cost*root(20))/8-tiny


def certificates():
    lines=iter(Path(__file__).with_suffix('.txt').read_text().splitlines())
    for key in (1,0):
        k,l=next(lines).split()
        assert int(k)==key
        l=F(l)
        first,last=next(lines),next(lines)
        assert tuple(map(F,first.split()[:8]))==(1,0,0,0,0,0,0,0)
        assert 0<l<F(1,7) and bound(key,first)>l+tiny
        t=F(last.split()[0])
        a=bound(key,last)
        for q in (l,F(1,7)):
            assert a>7+(t-30)*q-12*root_bounds(q*(1-6*q))[0]+F(1,100)
    assert not list(lines)


def run():
    if not __debug__:
        raise SystemExit('Run with assertions enabled')
    certificates()
    verify()
    print('Conductor 60, class 1791. The last two with level eight on the conductor-twenty pair alone are excluded.')


if __name__=='__main__':
    run()
