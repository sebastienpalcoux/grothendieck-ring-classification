"""A sign constraint on eight coordinates in the last conductor-60 profile."""
from fractions import Fraction as F
from itertools import product
from oct60base import mul, roots, signature, units, r, Y, root_bounds
from oct60twosupport import verify


def hi(x):
    return root_bounds(x)[1]


def certificates():
    # The signs at each pair x, -x agree.
    intervals = list(roots())
    for code in (504, 505, 510):
        a = (1,)
        for i, u in enumerate(units+(r,Y)):
            if code >> i & 1:
                a = mul(a,u)
        signs = signature(a,intervals)
        assert all(not (((signs >> j) ^ (signs >> (7-j))) & 1) for j in range(4))

    A,B,L,P,Q,U,V,R,S = (F(x,100) for x in (-10,34,92,40,42,54,33,-2,-38))
    delta = (3*(A*A+B*B)/4+A*B+2+max(abs(2*A+k*B) for k in (1,2)))/(4*L)
    total = delta-P*P/2-P*Q/2-Q*Q/4
    for x,y,n in ((1,0,5),(-1,0,1),(0,1,1),(0,-1,1)):
        def term(m,h):
            shift = P*(x*x-y*y)+Q*x-(U+V*y if m>0 else R+S*y)
            return ((F(3,5)-B)*x-2*y-A*x*x)*m*h + L*x*x*h*h + shift*shift
        total += F(n,8)*max(term(m,h) for m,h in product((-1,1),(F(-1,5),1)))
    assert total < F('2.015')

    def cost(t):
        return hi(3*(11*t*t+(t-F(2,3))**2)/64)
    bound = (2*(hi(2)+hi(5))*hi(F(1,15))/3
             +(F('2.015')+cost(F(2,5)))*hi(F(1,12))
             +(cost(1)+F(1,2))*(2*hi(F(1,20))+hi(F(1,60))))
    assert bound+F('1e-8')<F('1.999')


def run():
    certificates()
    verify()
    print('Conductor 60. The last two tuples in class 1791 are excluded.')
