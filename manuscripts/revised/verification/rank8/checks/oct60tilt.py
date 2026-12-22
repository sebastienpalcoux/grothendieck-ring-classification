"""The two four-entry supports in the class-1791 conductor-twenty pair."""
from fractions import Fraction as F
from pathlib import Path

from oct60base import norm, root_bounds, tiny, transform
from oct60twosupport import verify


def bound(omega, large, J, row):
    t,*z=map(F,row.split())
    r=z[:7]
    x,y,h0,h1,h2,f,g,o,a,b,k,*rows=z[7:]
    assert len(rows)==10 and min(f,g,o,a,b,k)>=0
    assert large or (a,b,k)==(0,0,0)
    assert max(map(abs,z+[t]))<=100
    X,Y=[-i*i for i in r],[2*i for i in r]
    result=x+y+t+sum(X)+sum(Y)
    root=lambda d:root_bounds(F(1,d))[1]

    # Joint norm bounds at the positive twist.
    sigma=tau=rho=F(0)
    for i,d in enumerate((12,60)):
        u,v,w,c,K=rows[5*i:5*i+5]
        assert K>=0 and (d==omega or v==w==0) and (d==J or not c)
        if K:
            C=F(8 if i==0 else 2,9)
            cost=(u*u+max(abs(v),abs(w))**2)/d+C*c*c/5
            result-=cost/K+K*(1+F(int(d==J),36)/C)
        else:
            assert not(u or v or w or c)
        sigma-=v
        tau+=w
        rho+=2*c
        p,_=transform(x,X,2*i,1)
        p-=2*u+2*(b if i==0 else 0)
        zz=t-F((2309,5163)[i],1000)*(K+(k if i==0 else 0))
        result-=max(abs(p),3*abs(zz)/2)*root(d)

    # The angle at the negative twist.
    if k:
        result-=k+(F(8,45)*a*a+F(1,12)*b*b+F(861,5000)*a*b)/k
    else:
        assert not(a or b)
    result-=o*(F(914,1000) if large else F(3,4))*root(5)
    p,_=transform(x,X,2,0)
    q,_=transform(y,Y,2,0)
    p+=rho-2*a-o
    q-=rho+2*a+o
    result-=(abs(p-q-t)+2*abs(-(p-t)/2-q))*root(5)/3

    # The remaining two conjugate pairs.
    p,c=transform(x,X,1,0)
    q,s=transform(y,Y,1,0)
    result-=2*root(15)*(2*max(norm(p+s,c-q),3*abs(t)/2)
                        +max(norm(-p/2+s,-c/2-q),3*abs(t)/4))/3
    p,c=transform(x,X,1,1)
    q,s=transform(y,Y,1,1)
    p+=sigma
    c+=tau
    q-=(f+g)/2
    s-=g*F(11,200)
    result-=(f*F(851,1000)+g*F(794,1000))*root(20)
    phases=((1,1),(-F(1,3),1),(0,-F(1,2)),(0,0))
    h=(h0,h1,h2,0)
    cost=F(0)
    for u in (-1,1):
        cost+=max(norm(u*r*j*p,u*r*(j*c+a*t))+v
                  for (j,a),v in zip(phases,h) for r in (1,-F(1,7)))/4
        cost+=max(norm(-2*u*r*j*s,2*u*r*j*q)-v
                  for (j,a),v in zip(phases,h) for r in (1,-F(1,7)))/4
    return (result-2*cost*root(20))/8-tiny


def certificates():
    lines=iter(Path(__file__).with_suffix('.txt').read_text().splitlines())
    for key in ((12,1,12),(12,1,60),(60,1,0),(12,0,0),(60,0,0)):
        *ids,l=next(lines).split()
        assert tuple(map(int,ids))==key
        l=F(l)
        first,last=next(lines),next(lines)
        assert tuple(map(F,first.split()[:8]))==(1,0,0,0,0,0,0,0)
        assert 0<l<F(1,7) and bound(*key,first)>l+tiny
        t=F(last.split()[0])
        a=bound(*key,last)
        for q in (l,F(1,7)):
            assert a>7+(t-30)*q-12*root_bounds(q*(1-6*q))[0]+F(1,250)
    assert not list(lines)


def run():
    if not __debug__:
        raise SystemExit('Run with assertions enabled')
    certificates()
    verify()
    print('Conductor 60, class 1791. The conductor-twenty pair leaves six tuples in two orders.')


if __name__=='__main__':
    run()
