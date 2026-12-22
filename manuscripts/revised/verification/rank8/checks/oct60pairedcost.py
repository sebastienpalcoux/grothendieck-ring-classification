"""Two phases at five. All decimal thresholds are rational."""
from fractions import Fraction as F
from oct60base import root_bounds
from oct60twosupport import verify

def hi(x):
    return root_bounds(F(x))[1]

def low(x):
    return root_bounds(F(x))[0]

def check():
    eps = F(1,10**8)
    for x,y,z,k in [(4,2,2,488),(2,4,2,665),(2,4,4,810),
                    (3,4,3,899),(1,4,3,576)]:
        u,v,w,h = F(x,4),F(y,4),F(z,4),F(k,1000)
        def L(b):
            return (F(2,3)*hi(F(1,15))*(hi(1+b*b)+2*hi(F(1,4)+b*b))
                    +(u+2*b*(1-u))*hi(F(1,12))
                    +2*(v+2*b*(1-v))*hi(F(1,20))
                    +(w+2*b*(1-w))*hi(F(1,60)))
        assert L(1)+h*hi(F(1,5))+eps < 2
        if k <= 665 and k != 576:
            b = F(1,20)
            assert 1+b > L(b)+b*hi(F(1,5))+eps
        else:
            assert h*h > max(8*u/9,2*w/9)+F(1,36)
        if k==665:
            assert F(5,6)*u < h*h and 2*w/9+F(1,36) < h*h
            a = F(914,1000)
            assert (F(1,6)+hi(F(8,9)))/2 < h
            assert a*hi(u) < h
            # The derivative at the upper endpoint is positive.
            assert 1 > a*F(3,4)*hi(2)
            assert (F(2,3)+a*hi(F(1,2)))/2 < F(657,1000) < h
            assert L(1)+F(2,3)*hi(F(1,5))+eps-u*low(F(1,12)) < 2
    assert 1-F(1,5)>F(40,57)

def run():
    check()
    verify()
    print("Conductor 60, class 1791. Both phases at five remove 258 tuples, leaving 740 in 29 orders.")

if __name__ == "__main__":
    run()
