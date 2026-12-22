"""A support dichotomy at three and the penalty at five."""
from fractions import Fraction as F
from oct60base import root_bounds, tiny
from oct60half import lower
from oct60twosupport import verify


def certificates():
    k = (1,1,F(1,2),1,F(1,2),0,0,1,1,0,-1,0)

    def test(x,y,d,t,a=(0,)*7):
        A = [-r*r-(-1)**i*d for i,r in enumerate(a,1)]
        B = [2*r-(-1)**i*7*d for i,r in enumerate(a,1)]
        return (lower(k,(x-d,y-7*d,0),A,B,t)
                - root_bounds(F(1,12))[1]*F(9,2)*d)

    l = F(1244,10000)
    assert test(F(37321,10000),F(27321,10000),F(488,10000),1)>l+tiny
    t=F(7401,1000)
    a=[F(z,1000) for z in (463,1519,1070,596,1548,1001,1163)]
    bound=test(F(19165,1000),F(18896,1000),F(297,1000),t,a)
    for z in (l,F(1,7)):
        assert bound>7-30*z-12*root_bounds(z*(1-6*z))[0]+t*z+F(1,200)


def run():
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    certificates()
    verify()
    print("Conductor 60. The support dichotomy leaves 188 tuples in 19 orders.")


if __name__ == "__main__":
    run()
