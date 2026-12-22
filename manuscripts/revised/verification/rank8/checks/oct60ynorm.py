"""Second rotation and the contact norm at conductor sixty."""
from fractions import Fraction as F
from oct60base import root_bounds, tiny
from oct60half import lower
from oct60twosupport import verify


def certificates():
    u=F(3,4)
    k=(1,1,u,u,u,0,0,1,1,F(-1,2),F(-1,2),F(-1,2))
    d0=F(914,1000)
    h=F(792,1000)
    assert d0**2*u<h**2 and (F(2,3)+d0)/2<h

    def test(x,y,d,c,t,a=(0,)*7):
        A = [-r*r-(-1)**(i//2)*d for i,r in enumerate(a,1)]
        B = [2*r-(-1)**(i//2)*d-(-1)**i*c for i,r in enumerate(a,1)]
        return (lower(k,(x-d,y-d-c,0),A,B,t)
                - root_bounds(F(1,5))[1]*h*d
                - root_bounds(F(1,12))[1]*F(3,10)*c)

    l=F(134,1000)
    d=F(808,1000)
    assert test(F(7464,1000),F(6464,1000),d,d,1)>l+tiny
    t=F(398,100)
    a=[F(z,100) for z in (58,133,101,115,105,105,96)]
    bound=test(F(2262,100),F(2385,100),F(259,100),F(296,100),t,a)
    for z in (l,F(1,7)):
        assert bound>7-30*z-12*root_bounds(z*(1-6*z))[0]+t*z+F(1,100)


def run():
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    certificates()
    verify()
    print("Conductor 60. The contact norm leaves 172 tuples in 11 orders.")


if __name__ == "__main__":
    run()
