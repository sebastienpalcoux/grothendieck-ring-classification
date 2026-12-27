"""The projection at five and final bound at conductor sixty."""
from fractions import Fraction as F
from itertools import product
from oct60base import root_bounds
from oct60twosupport import verify


def hi(x):
    return root_bounds(x)[1]


def certificates():
    P,Q,U,V,R,S = (F(x,1000) for x in (221,778,717,327,-275,54))
    total = F('.648')-P*P/2-P*Q/2-Q*Q/4
    assert F('.648')**2>F('2.4')*F('.418')**2 and F('.775')**2>F('.6')
    for x,y,n in ((1,0,5),(-1,0,1),(0,1,1),(0,-1,1)):
        def term(m,h):
            shift = P*(x*x-y*y)+Q*x-(U+V*y if m>0 else R+S*y)
            return (x-2*y)*m*h + F('.775')*x*x*h*h + shift*shift
        total += F(n,8)*max(term(m,h) for m,h in product((-1,1),(F(-1,5),1)))
    assert total == F('2.32387575') < F('2.324')
    bound = (2*(hi(2)+hi(5))*hi(F(1,15))/3
             + F('2.324')*hi(F(1,12))
             + 2*(1+hi(F(1,24)))*hi(F(1,20)) + F(5,4)*hi(F(1,60)))
    assert bound+F('1e-8')<F('1.9991')


def run():
    certificates()
    verify()
    print('Conductor 60. The last two tuples in class 1791 are excluded.')
