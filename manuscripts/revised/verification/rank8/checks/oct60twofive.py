"""The cost at twenty with a vanishing matrix coefficient at five."""
from fractions import Fraction as F

import oct60twosupport
from oct60base import norm, transform, root_bounds, tiny
from oct60half import lower


def bound(r, s, x, y, l, m, t=1, a=(0,)*7):
    k = tuple(F(i, 16) for i in (16,16,16,8,16,r,0,16,16,-16,0,-16))
    A, B = [-v*v for v in a], [2*v for v in a]
    low = lower(k, (x, y, 0), A, B, t)
    p, q = transform(x, A, 1, 1)
    u, v = transform(y, B, 1, 1)
    f = -F(1, 3)
    old = max(norm(j*p, j*q+t) for j in (1, f))/2+norm(u, v)
    J = F(0)
    for d in (-1, 1):
        J += F(1+s*d, 4)*max(norm(d*j*g*p+l, d*(j*q+k*t)*g+m)
                                for j, k in ((1,1),(f,1),(0,-F(1, 2)),(0,0))
                                for g in (1,-F(1, 7)))
        J += F(1+d, 4)*max(norm(-2*d*j*v-l, 2*d*j*u-m) for j in (1, f))
    # The old and new costs use the same upper radical, with multiplicity two.
    return low+(old-J)*root_bounds(F(1, 20))[1]/4


def certificates():
    rows = (
        (0,0,127,(2,1,F(1,10),F(2,3)),(125,125,5,F(125,2),65),
         (57,146,108,154,57,113,94)),
        (0,1,130,(3,2,-1,F(4,3)),(263,231,-94,121,55),
         (70,146,92,196,55,98,92)),
        (0,-1,134,(3,2,1,F(4,3)),(90,125,36,56,35),
         (68,94,81,159,49,177,122)),
        (8,-1,134,(3,2,1,F(4,3)),(90,125,36,56,35),
         (68,94,81,159,49,177,122)))
    for r, s, n, first, second, a in rows:
        l = F(n, 1000)
        assert bound(r, s, *first) > l+tiny
        x, y, h, m, t = (F(i)/10 for i in second)
        test = bound(r, s, x, y, h, m, t, [F(i, 100) for i in a])
        for u in (l, F(1, 7)):
            assert test > 7-30*u-12*root_bounds(u*(1-6*u))[0]+t*u+F(1, 50)


def run():
    if not __debug__:
        raise SystemExit('Use Python without -O or PYTHONOPTIMIZE')
    certificates()
    oct60twosupport.verify()
    print('Conductor 60, class 1791. Separation at five leaves 1162 tuples in 31 orders.')


if __name__ == '__main__':
    run()
