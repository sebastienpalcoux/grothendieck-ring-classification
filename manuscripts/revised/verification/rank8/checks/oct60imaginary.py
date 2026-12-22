"""Two imaginary phases and a proportionality calculation at conductor twenty."""
from fractions import Fraction as F
from oct60base import root_bounds
from oct60twosupport import verify


def upper(x):
    return root_bounds(x)[1]


def certificates():
    p = (2*upper(F(5))+upper(F(2)))/3
    q = F(2,3)+upper(F(5,72))
    assert F(11,12) < q and F(2,3)+upper(F(5,16))/3 < q
    for h, j, k in ((upper(F(17,36)), F(4,5), 1), (F(5,6), F(9,10), q)):
        total = (p*upper(F(1,15)) + upper(F(1,60)) + h*upper(F(1,5))/2
                 + j*upper(F(1,12)) + 2*k*upper(F(1,20)))
        assert total < F(1498,1000)


def run():
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    certificates()
    verify()
    print("Conductor 60. The remaining imaginary phases at five leave 88 tuples.")
