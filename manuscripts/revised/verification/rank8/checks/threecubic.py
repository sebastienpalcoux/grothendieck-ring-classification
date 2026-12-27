"""Two fixed points. Cubic negative characters and the second rotation."""

from fractions import Fraction
from itertools import product
from math import gcd, isqrt


# Basis 1,r,sigma(r) for the real subfield at 7.  Here sigma is
# Frobenius at two.  The other two conjugates sum to -1-r.
def mul(x, y):
    a, b, c = x
    d, e, f = y
    return (a*d+2*b*e+c*f-b*f-c*e, a*e+b*d-c*f,
            a*f+c*d+b*e-c*f-b*f-c*e)


def scale(x, n):
    return tuple(n*i for i in x)


def sigma(x):
    a, b, c = x
    return a-c, -c, b-c


def rho(x):
    return sigma(sigma(x))


def trace(x):
    return 3*x[0]-x[1]-x[2]


def adj(x):
    return mul(sigma(x), rho(x))


def norm(x):
    return mul(x, adj(x))[0]


def inv(x):
    return scale(adj(x), Fraction(1, norm(x)))


def square_discriminants(c):
    n = c*c
    for b in range(9, n//4+5):
        delta = n*(n*b*b-4*n*n-4*b**3-27*n+18*b*n)
        if delta > 0 and isqrt(delta)**2 == delta:
            yield b


def add(*xs):
    return tuple(sum(t) for t in zip(*xs))


def run():
    assert [list(square_discriminants(c)) for c in (7,9)]==[[14],[18]]
    one,r=(1,0,0),(0,1,0)
    x,y=add(one,rho(r)),scale(sigma(r),-1)
    G=(6,3,1)
    assert mul(G,(2,-1,0))==scale(one,7)
    assert mul(rho(G),mul(add(one,r),add(one,r)))==G
    assert add(one,scale(x,-1),y)==add(one,r)
    for i,a in enumerate((one,x,y)):
        for j,b in enumerate((one,x,y)):
            assert trace(mul(mul(a,b),inv(rho(G))))==int(i==j)

    # F0 is the primitive integral vector on the line F/rho(F)=u^2.
    data=[]
    for p,q in product((-1,1),repeat=2):
        u=add(one,scale(x,p),scale(y,q))
        if p==q==-1:
            assert norm(u)==-7
            continue
        assert abs(norm(u))==1
        U=mul(u,u)
        t=add(one,U,mul(U,rho(U)))
        m=gcd(*t)
        F=tuple(a//m for a in t)
        assert mul(rho(F),U)==F and norm(F)>0
        s=trace(inv(F))
        A=trace(mul(F,inv(mul(rho(F),rho(F)))))
        assert s.denominator==(A-s).denominator==1
        data.append((F,norm(F),int(s),int(A-s)))
    assert data==[((6,3,1),49,1,2),((2,-1,1),1,5,14),((2,-3,-5),7,3,50)]
    print("Two fixed points, cubic negative orbit:",data)


if __name__=="__main__":
    run()
