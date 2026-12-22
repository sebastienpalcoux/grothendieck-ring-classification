"""The last radical coefficient and the norm in Q(sqrt(2),sqrt(3))."""
from fractions import Fraction
from math import gcd
from octmultinonzero import verify


def witness():
    d = (1, 3, 2, 6, 5, 15, 10, 30)

    def times(x, y):
        w = [0]*8
        for i, a in enumerate(x):
            for j, b in enumerate(y):
                w[i^j] += a*b*gcd(d[i], d[j])
        return tuple(w)

    h = Fraction(1, 2)
    rho = (1, 0, h, -h)
    phi_inverse = (-h, 0, 0, 0, h)
    factors = [rho, rho, (0,1), (0,0,0,0,-1), (h,0,0,0,-h),
               (0,0,h,-h), (1,0,-1)] + [(1,0,1)]*3 + [phi_inverse]*5
    factors.extend([(3,0,0,0,0,0,1), (11,0,0,0,0,0,0,-2)])
    w = (1,)
    for t in factors:
        w = times(w,t)
    assert w == (720,-390,30,0,-6,-8,210,-129)
    a = times(tuple(0 if i<4 else 2*c for i,c in enumerate(w)),
              (0,0,0,0,0,0,0,Fraction(1,60)))
    assert a == (-129,70,-4,-1,0,0,0,0)
    n = (1,)
    for g in range(4):
        n = times(n,tuple((-1)**bin(i&g).count("1")*u for i,u in enumerate(a)))
    assert n == (-347519,0,0,0,0,0,0,0)
    assert n[0] % 7 == 3 and 3 not in {k*k % 7 for k in range(7)}


def run():
    if not __debug__:
        raise SystemExit('Assertions are required')
    witness()
    verify()
    print('Conductor 120, valuation 13/2. All seven vacuum coefficients are nonzero.')


if __name__ == '__main__':
    run()
