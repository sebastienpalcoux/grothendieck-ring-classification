"""Joint cost on the two dyadic levels of the character at twelve."""
from fractions import Fraction as F
from oct60contact import verify
from oct60base import root_bounds, transform, tiny
from oct60half import lower


def replacement(k, s, w, weights, A, B, t, lam):
    x, y, h = weights
    assert k[2] == F(1, 2) and k[9] == 0
    a, b = transform(x, A, 0, 1)[0], transform(y, B, 0, 1)[0]
    z = F(3, 2)*abs(h+t)
    old = max(abs(a), z)/2 + abs(b)
    J = F(0)
    for d in (-1, 1):
        J += (F(1, 2)+2*d*s)/2 * max(abs(d*a+lam), abs(-d*a/5+lam), z)
        J += (F(1, 2)+d*w)/2 * max(abs(2*d*b+lam), abs(2*d*b/5-lam))
    # Replace the old cost before rounding the positive radical upwards.
    return lower(k, weights, A, B, t) + (old-J)*root_bounds(F(1, 12))[1]/8


def certificates():
    profiles = ((8,16,8,16,8,8,0,0,16,0,-16,0),
                (16,0,8,16,8,8,0,16,-16,0,-16,0),
                (16,16,8,16,8,0,0,16,16,0,-16,0))
    for h, profile in enumerate(profiles, 1):
        k = tuple(F(i, 16) for i in profile)
        for i, j in ((1,1),(1,0),(0,1)) if h == 1 else ((1,1),):
            s, w = F(i, 4), F(j, 2)
            def test(x, y, lam, t=0, r=(0,)*7):
                A, B = [-u*u for u in r], [2*u for u in r]
                return replacement(k, s, w, (x, y, 0), A, B, t, lam)
            if h == 2:
                assert test(5, 2, -2) > F(1, 1000)
                continue
            if h == 1:
                l, t = F(122, 1000), 8
                assert test(F(5, 2), F(3, 2), -1, 1) > l+tiny
                r = (60,94,79,57,173,118,165)
                x, y, lam = F(178, 10), F(151, 10), -F(35, 4)
            else:
                l, t = F(13, 100), 3
                assert test(3, 2, -F(3, 2), 1) > l+tiny
                r = (70,110,120,50,210,80,120)
                x, y, lam = 20, 19, -10
            bound = test(x, y, lam, t, [F(u, 100) for u in r])
            for u in (l, F(1, 7)):
                assert bound > 7-30*u-12*root_bounds(u*(1-6*u))[0]+t*u+F(1, 100)


def run():
    if not __debug__:
        raise SystemExit('Use Python without -O or PYTHONOPTIMIZE')
    certificates()
    verify()
    print('Conductor 60, class 1791. The joint cost leaves 1524 tuples in 39 orders.')


if __name__ == '__main__':
    run()
