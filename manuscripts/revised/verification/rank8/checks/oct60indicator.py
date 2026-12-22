"""An exhausted real orbit and the central indicators at order 18."""
from fractions import Fraction as F
from oct60base import transform, root_bounds, norm, tiny
from oct60twosupport import verify


def bound(x,y,t,*r):
    x,y,t=map(F,(x,y,t))
    r=list(map(F,r)) or [F(0)]*7
    assert len(r)==7
    A=[-a*a for a in r]
    B=[2*a for a in r]
    total=x+y+t+sum(A)+sum(B)
    for d,m,n,f in ((12,0,1,1),(15,1,0,2),(20,1,1,2),(5,2,0,1),(60,2,1,1)):
        a,c=transform(x,A,m,n)
        b,z=transform(y,B,m,n)
        if d in (12,60):
            J=max(abs(a),3*t/2)/2+abs(b)*(F(3,5) if d==12 else 1)
        elif d==15:
            J=(max(norm(a+z,c-b),3*t/2)+norm(b,z))/2
        elif d==20:
            J=max(norm(a,c+t),norm(-a/3,t-c/3))
        else:
            J=(abs(a-t-b)+2*abs((a-t)/2+b))/3
        total-=f*J*root_bounds(F(1,d))[1]
    return total/8-tiny


def certificates():
    l=F('.126')
    assert bound('3.06','2.06',1)>l+tiny
    t=F('6.88')
    b=bound('21.12','20.82',t,'.47','.99','.77','.62','1.65','1.36','1.59')
    for z in (l,F(1,7)):
        upper=7-30*z-12*root_bounds(z*(1-6*z))[0]+t*z
        assert b>upper+F(1,20)


def run():
    certificates()
    verify()
    print('Conductor 60. Four central indicators leave four tuples in two orders.')
