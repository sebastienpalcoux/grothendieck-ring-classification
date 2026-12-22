"""Two compressed columns at prime three, order index 59."""
from oct60twosupport import verify
from fractions import Fraction as F
from math import isqrt

def root(n):
    return F(isqrt(n*10**18),10**9)

def run():
    # Lower bound from Fourier inversion on the two vacuum entries.
    l = 2 - 2*(root(2)+root(5)+F(2,10**9))/(3*root(15))
    l -= F(5,2)/root(20)+F(5,4)/root(60)+F(1,10**8)
    l*=root(12)
    assert l>F(2256,1000)
    assert F(45,100)+F(1,2)+F(155,100)*F(792,1000)<l
    assert F(914,1000)**2/2<F(418,1000)
    assert F(2,3)-F(9,16)*F(2,3)**2<F(418,1000)
    L = F(155,100)*F(418,1000)-F(81,200)
    for x,y,weight in ((1,0,5),(-1,0,1),(0,1,1),(0,-1,1)):
        w=2*x*x-1
        a=[]
        for m,u,v,z in ((1,19,65,29),(-1,7,-46,-60)):
            t=F(u+v*x+z*y,100)
            for h in (F(-1,5),F(1)):
                a.append((x-2*y)*m*h+F(155,200)*x*x*h*h+F(81,100)*(w-t)**2)
        L+=weight*max(a)/8
    assert L<F(223,100)
    verify()
    print("Conductor 60. Contact costs leave 138 tuples in nine orders.")

if __name__=="__main__":
    run()
