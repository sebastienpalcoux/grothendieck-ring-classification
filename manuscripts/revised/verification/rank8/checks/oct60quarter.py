"""The two imaginary phases of the conductor-five vector."""
from fractions import Fraction as F
from oct60base import root_bounds, tiny
from oct60half import lower
from oct60twosupport import verify


def high(x):
    return root_bounds(F(x))[1]


def certificates():
    for i,j,k,r,h in [(2,4,2,2,551),(3,3,3,2,535),(2,4,4,0,810),(3,4,3,0,899)]:
        a,b,c,x,y = F(i,4),F(j,4),F(k,4),F(r,4),F(h,1000)
        L = ((1+2*x)*high(2)+(1-x)*high(5))*F(2,3)*high(F(1,15))
        L += (2-a)*high(F(1,12))+2*(2-b)*high(F(1,20))+(2-c)*high(F(1,60))
        assert L+y*high(F(1,5))+F(1,10**8)<2
        if r:
            assert y*y>max(F(8,9)*(a-F(1,2)),F(2,9)*c)+F(1,36)
        else:
            assert y*y>max(F(8,9)*a,F(2,9)*c)+F(1,36)
    p=tuple(F(i,4) for i in (4,4,0,4,4,2,0,4,4,4,-4,-4))
    def val(row):
        t,*v=map(F,row.split())
        x,y,c=v[7:]
        A=[-z*z+(-1)**(i//2)*c for i,z in enumerate(v[:7],1)]
        B=[2*z+(-1)**(i//2)*c for i,z in enumerate(v[:7],1)]
        return lower(p,(x+c,y+c,0),A,B,t)-abs(c)*high(F(1,5))/2
    z=F(114,1000)
    assert val('1 0 0 0 0 0 0 0 2.366 1.366 -.171')>z+tiny
    a=val('10.48 1.05 .30 1.32 .34 1.78 .63 2.51 19.14 16.06 -1.61')
    for q in (z,F(1,7)):
        assert a>7+(F('10.48')-30)*q-12*root_bounds(q*(1-6*q))[0]+F(1,10)


def run():
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    certificates()
    verify()
    print("Conductor 60, class 1791. The imaginary and real phases leave 594 tuples on 28 orders.")


if __name__=='__main__':
    run()
