"""A rational Fibonacci vector of denominator three at a free line."""
from math import isqrt
from itertools import product


def signed_divisors(a,b,c):
    for sign,i,j,k in product((1,-1),range(a+1),range(b+1),range(c+1)):
        yield sign*2**i*3**j*5**k


def run():
    # Coefficients are ordered 1,f in the real quadratic field.
    def mul(x,y):
        a,b=x
        c,d=y
        return a*c+b*d,a*d+b*c+b*d

    def add(x,y):
        return x[0]+y[0],x[1]+y[1]

    def norm(x):
        a,b=x
        return a*a+a*b-b*b

    for i,(A,B) in enumerate([((0,1),(-2,2)),((0,2),(2,1)),((0,-2),(1,2))]):
        a,b=mul(A,A),mul(B,B)
        assert abs(norm(add(a,b)))==(45,81,45)[i]
        c=add(a,(-b[0],-b[1]))
        d=mul((2,0),mul(A,B))
        # Verify the two affine expressions in v,t,N by polarization.
        def value(x):
            return norm(add(c,mul(d,x)))
        assert (norm(c),value((1,0))-norm(c)-norm(d),
                value((0,1))-norm(c)+norm(d),norm(d))==(
            (1,0,-20,-80) if i==1 else (-11,-36,-68,16))
    assert 400*45**2==2**4*3**4*5**4
    assert 400*81**2==2**4*3**8*5**2
    possible=set()
    ylist=sorted(y for y in signed_divisors(4,8,2) if (1-81*y)%20==0)
    for y,x in product(ylist,signed_divisors(4,4,4)):
        U=(1-81*y)//20
        V,r=divmod(-68*U-11-81*x,36)
        if r:continue
        b=12*V+16*U-1
        c=V**2+V*U-U**2
        D=b*b-64*c
        if D<0 or isqrt(D)**2!=D:continue
        for k in (-isqrt(D),isqrt(D)):
            n,r=divmod(-b+k,32)
            if not r:
                v,t=8*n+V,U-4*n
                assert norm((v,t))==n
                possible.add((v,t))
    print("Denominator three, second norms and parameters",ylist,sorted(possible))
    assert possible=={(13,-8),(-5,-8)}


if __name__=='__main__':
    run()
