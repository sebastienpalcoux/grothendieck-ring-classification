"""A pair of matrix elements and estimates at twelve, fifteen and sixty."""
from fractions import Fraction as F
from oct60base import root_bounds
from oct60twosupport import verify


def hi(x):
    return root_bounds(x)[1]


def certificates():
    # The spectral estimates at twelve, on W = +1 and W = -1.
    k, h, t, s = F(5,7), F(6,7), F(1,3), F(4,35)
    for g, j in ((F(1), 1), (-F(1,7), 1), (-F(1,5), 0), (F(1,35), 0)):
        assert k*(g-t)**2-s*j <= F(64,315)
        assert abs(2*g-h)+k*t*t+s*j <= F(421,315)
    assert F(64+421,630)==F(97,126)
    lo = root_bounds(2)[0]
    r = F('.85')
    assert (F(97,126)+(1+r*r-lo*r)/(4*k))*hi(F(1,12)) < F('.2749')

    # The smaller group in C. At fifteen we include both conjugate modes.
    x, y = F('.25'), F('.4')
    a2, b2 = (1-x)**2+y*y, (1-y)**2+x*x
    assert x*hi(2) < F('.6')
    assert hi((x*x+y*y)/15)+hi((4*a2+6*b2+F('.36')*(3-2*lo))/20) < F('.6456')
    assert hi(F(1,60))+hi((F('.5825')-F('.15')*lo)/120) < F('.1847')

    # The final vacuum estimates.
    a, b, c, d, e = [hi(F(1,n)) for n in (12,15,20,5,60)]
    J = (4*hi(2)+hi(5))*b/3
    err = F(1,10**8)
    assert F('1.1')*a + J + 4*c/3 + d + 3*e/2 + err < F('1.94')
    assert F('.2749') + J + (4+hi(2))*c/3 + d + 3*e/2 + err < F('1.999')
    assert F('.2749') + F('.6456') + 2*c + d + F('.1847') + err < F('1.9997')


def run():
    certificates()
    verify()
    print('Conductor 60. A split support leaves two tuples in one order.')
