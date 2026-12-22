"""Four short rows at twist -1 in the conductor-sixty pair."""
from fractions import Fraction as F

from oct60twosupport import verify

from oct60base import norm, transform, root_bounds, tiny
from oct60half import lower


def bound(s,w,row):
    k = tuple(F(i,16) for i in (16,16,16,8,16,8,0,16,16,-16,0,-16))
    t,*r = map(F,row.split())
    u=r[:7]
    x,y,c,d,f,l,m,*z = r[7:]
    assert len(z)==3 and (not f or w==0)
    z.append(F(0))
    A,B=[],[]
    for i,h in enumerate(u,1):
        a,b=(-1)**(i//2),(-1)**(i%2)
        t0=(1,-1,1,-1,-1,1,-1,1)[i]
        t1=(1,-1,F(11,100),-F(11,100),-1,1,-F(11,100),F(11,100))[i]
        A.append(-h*h+c*a+d*F(24*b*(1+a)+7*t0,25))
        B.append(2*h+c*a+f*t1)
    low=lower(k,(x,y,0),A,B,t)
    root=lambda n:root_bounds(F(1,n))[1]
    low-=abs(c)*F(914,1000)*root(5)
    low-=abs(f)*F(794,1000)*root(20)+abs(d)*(root(12)+root(60))
    x0,x1=transform(x,A,1,1)
    y0,y1=transform(y,B,1,1)
    r=-F(1,3)
    old=max(norm(j*x0,j*x1+t) for j in (1,r))/2+norm(y0,y1)
    J=F(0)
    phases=((1,1),(r,1),(0,-F(1,2)),(0,0))
    for h in (-1,1):
        J+=F(1+h*s,4)*max(norm(h*g*j*x0+l,h*g*(j*x1+a*t)+m)+u
                          for (j,a),u in zip(phases,z) for g in (1,-F(1,7)))
        J+=F(1+h*w,4)*max(norm(-2*h*g*j*y1-l,2*h*g*j*y0-m)-u
                          for (j,a),u in zip(phases,z) for g in (1,-F(1,7)))
    return low+(old-J)*root(20)/4

def certificates():
    samples = (
        (0,1,120,
         '1 0 0 0 0 0 0 0 2.194 1.194 -.171 0 0 .205 1.170 -.483 .034 0',
         '8.67 .646 1.087 .796 1.389 .452 1.655 1.405 14.260 14.473 -1.366 0 0 .971 10.867 -6.008 -1.187 -4.325'),
        (1,1,125,
         '1 0 0 0 0 0 0 0 4.895 5.578 -.797 -.765 0 -2.866 3.301 0 -1.796 .593',
         '6.999 .716 1.093 .646 1.690 .511 1.404 1.425 29.198 35.728 -4.632 -3.747 0 -18.464 17.708 -3.974 -15.627 0'),
        (1,0,121,
         '1 0 0 0 0 0 0 0 1.909 .898 -.130 0 -.011 -.858 -.460 -.324 -.656 -.314',
         '8.365 .635 1.131 .765 1.383 .456 1.622 1.447 13.732 13.357 -1.347 0 -1.058 -7.204 -3.856 -2.721 -5.542 -2.626'))
    for s,w,i,first,last in samples:
        l=F(i,1000)
        assert bound(s,w,first)>l+tiny
        b=bound(s,w,last)
        t=F(last.split()[0])
        for q in (l,F(1,7)):
            assert b>7+(t-30)*q-12*root_bounds(q*(1-6*q))[0]+F(1,200)


def run():
    if not __debug__:
        raise SystemExit('Run with assertions enabled')
    certificates()
    verify()
    print('Conductor 60, class 1791. The conductor-twenty pair leaves 30 tuples in eight orders.')


if __name__=='__main__':
    run()
