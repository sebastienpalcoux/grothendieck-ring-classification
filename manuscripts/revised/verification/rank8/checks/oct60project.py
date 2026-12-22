"""Two local spectral projections for order index 38."""
from fractions import Fraction as F
from oct60base import transform, root_bounds, norm, tiny
from oct60twosupport import verify


def hi(x):
    return root_bounds(x)[1]


def bound(case,row):
    x,y,t,L,m,n,u,v,*r = map(F,row.split())
    r = r or [F(0)]*7
    assert len(r) == 7 and t>0 and L>0
    A=[-a*a for a in r]
    B=[2*a for a in r]
    total=x+y+t+sum(A)+sum(B)
    k=hi(F(1,2))
    for d,h,l,f in ((12,0,1,1),(15,1,0,2),(20,1,1,2),(5,2,0,1),(60,2,1,1)):
        a,c=transform(x,A,h,l)
        b,z=transform(y,B,h,l)
        if d==12:
            S=4*abs(b)/105
            e=2*L/3 if case=='C' else F(0)
            def endpoint(delta):
                return max(3*t/2-10*S,
                    *(abs(delta*(g*a-L)+e)-S for g in (1,F(-1,7))),
                    *(abs(delta*(g*a-L)+e) for g in (F(-1,5),F(1,35))))
            J=(5*endpoint(1)+endpoint(-1))/8+11*abs(b)/35
            if case=='B':
                J+=k*L
        elif d==15:
            def cost(g):
                return max(norm(g*a+z,g*c-b),3*abs(g)*t/2)
            J=(2*cost(1)+cost(F(-1,2)))/3
        elif d==20:
            def cost(j,w):
                g=(F(1),F(-1,7))
                return (3*max(norm(G*j*a-m,G*(j*c+w*t)-n) for G in g)
                       +max(norm(-2*G*j*z-u,2*G*j*b-v) for G in g))/4
            J=max(cost(j,w) for j,w in ((1,1),(F(-1,3),1),(0,F(-1,2)),(0,0)))
            J+=(k if case=='C' else F(1,2))*norm(m,n)
        elif d==5:
            J=(abs(a-t-b)+2*abs((a-t)/2+b))/3
        else:
            J=3*max(abs(a),3*t/2)/4+abs(b)/2
        total-=f*J*hi(F(1,d))
    return total/8-tiny


def certificates():
    for j in (1,F(-1,3),0):
        r=F(1,8) if j==F(-1,3) else 0
        for g in (F(1),F(-1,7)):
            assert abs(g*j-F(1,4))+r<=F(3,4)
            assert abs(-g*j-F(1,4))+r<=F(5,4)
            assert norm(F(3,4),2*g*j-F(6,7))-3*r<=F(11,8)
    assert (F(19,20)*hi(F(1,12))+(4*hi(2)+hi(5))*hi(F(1,15))/3+
            F(31,16)*hi(F(1,20))+hi(F(1,5))+F(5,4)*hi(F(1,60))+tiny < F('1.996'))
    for case,l,first,second in (
        ('B','.1258',
         '3.989 2.989 1 1.5386 1.13485 .38842 0 2.5618',
         '21.183 24.6556 6.91 7.7509 5.5711 2.5309 -.179 20.2797 '
         '.47883 1.04793 .81543 .90254 .8834 1.63685 1.50869'),
        ('C','.12369',
         '3.8679 2.8679 1 .89553 1.10057 .29818 0 2.45823',
         '21.35 24.5168 7.6249 4.86568 5.35962 1.85533 -.51441 20.3428 '
         '.46516 1.06738 .82285 .84164 .91504 1.56084 1.61585')):
        l=F(l)
        assert bound(case,first)>l+tiny
        t=F(second.split()[2])
        for z in (l,F(1,7)):
            upper=7-30*z-12*root_bounds(z*(1-6*z))[0]+t*z
            assert bound(case,second)>upper+F(1,10000)


def run():
    certificates()
    verify()
    print('Conductor 60. Local spectral projections leave six tuples in three orders.')
