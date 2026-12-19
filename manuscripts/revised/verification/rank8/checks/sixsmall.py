"""Positive codegrees for (5,13) and (8,7)."""
from fractions import Fraction as F
from sixpositive import tests, up, irr, equal, distinct


def run():
    for d,b,w in ((5,13,F(124,1000)),(8,7,F(128,1000))):
        x,y,h,c = tests(d,b)[1]
        assert x+y-c-up(4*h/3)>F(33,100)
        print("Small sextic computations",d,b)
        print("Quadratic",list(irr(d,b,w,400)))
        print("Equal",list(equal(d,b,w)))
        print("Distinct",list(distinct(d,b,w,512)))


if __name__=='__main__':
    run()
