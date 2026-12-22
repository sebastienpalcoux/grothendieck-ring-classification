"""Separation of the off-induction part of the type at twelve."""
from fractions import Fraction as F
from oct60base import root_bounds, tiny
from oct60half import lower
from oct60twosupport import verify


def certificates():
    k = tuple(F(v, 4) for v in (2,4,3,3,3,0,0,0,4,-2,-2,-2))

    def test(x, y, c, t, a=(0,)*7):
        A = [-u*u-(-1)**i*c for i,u in enumerate(a, 1)]
        B = [2*u-(-1)**i*c/2 for i,u in enumerate(a, 1)]
        return lower(k,(x,y,0),A,B,t) - c*F(4,5)*root_bounds(F(1,12))[1]

    l = F(134, 1000)
    assert test(F(23,10),F(115,100),F(11,100),1) > l+tiny
    t = F(36, 10)
    a = [F(b,100) for b in (74,102,95,127,146,82,95)]
    bound = test(F(125,10),9,F(12,10),t,a)
    for u in (l,F(1,7)):
        assert bound > 7-30*u-12*root_bounds(u*(1-6*u))[0]+t*u+F(1,50)


def run():
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    certificates()
    verify()
    print("Conductor 60. The period-two argument leaves 202 tuples in 21 orders.")


if __name__ == "__main__":
    run()
