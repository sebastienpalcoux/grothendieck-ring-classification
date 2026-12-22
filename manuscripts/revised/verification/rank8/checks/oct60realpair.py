"""A common signature at sixty for the two real modes."""
from fractions import Fraction as F
from oct60base import root_bounds, tiny
from oct60miss import replacement
from oct60twosupport import verify


def high(x):
    return root_bounds(F(x))[1]


def shift(x,y,c,l,r,u,t=0,a=(0,)*7):
    k = tuple(F(v,16) for v in (16,16,8,16,8,0,0,16,16,0,-16,0))
    A = [-a[i-1]**2+(c*(-1)**(i//2)+l*(-1)**i+r*(-1)**(i//2+i))/8
         for i in range(1,8)]
    B = [2*d for d in a]
    weight = (x+(c+l+r)/8,y,0)
    cost = 20*abs(c)*high(F(1,5))/57+high((l*l+r*r)/F(120))
    return replacement(k,F(0),F(1,2),weight,A,B,t,u)-cost/8


def certificates():
    for i,b in enumerate((F(1,10), F(1,8), F(1,5))):
        J5 = ((1+2*b)/3, b+(1-b)*F(20,57), b)[i]
        J15 = (high(1+b*b)+b)/2 if i<2 else (2*high(1+b*b)+high(F(1,4)+b*b))/3
        total = J5*high(F(1,5)) + 2*J15*high(F(1,15)) + 2*high(F(1,20))
        total += (1+b)*high(F(1,60)) + b*high(F(1,12))
        assert total < 1+b-F(1,200)
    lo = F(31,250)
    first = [F(k,8) for k in (31,15,-8,-31,-19,-12)]
    assert shift(*first,t=1) > lo+tiny
    x,y,c,l,r,u,t = [F(k,100) for k in (3069,1913,-863,-3469,-2184,-1153,769)]
    a = [F(k,100) for k in (72,127,123,43,174,82,120)]
    value = shift(x,y,c,l,r,u,t,a)
    for v in (lo,F(1,7)):
        assert value > 7-30*v-12*root_bounds(v*(1-6*v))[0]+t*v+F(1,100)


def run():
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    certificates()
    verify()
    print("Conductor 60, class 1791. The common sign at sixty excludes 56 tuples.")


if __name__ == "__main__":
    run()
