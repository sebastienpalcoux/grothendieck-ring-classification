"""The odd Weyl obstruction and the two possible contact estimates."""
from fractions import Fraction as F
from oct60base import norm, root_bounds, tiny, transform
from oct60twosupport import verify


def bound(row):
    x, y, t, *r = (F(v, 20) for v in row)
    r = r or [F(0)]*7
    A = [-a*a for a in r]
    B = [2*a for a in r]
    total = x+y+t+sum(A)+sum(B)
    assert t > 0 and len(A) == 7
    u = F(3, 4)
    for d, m, n, f in ((12,0,1,1),(15,1,0,2),(20,1,1,2),(5,2,0,1),(60,2,1,1)):
        a, c = transform(x, A, m, n)
        b, v = transform(y, B, m, n)
        if d == 12:
            J = u*max(abs(a), 3*t/2) + 3*abs(b)/10
        elif d == 60:
            J = u*max(abs(a), 3*t/2) + abs(b)/2
        elif d == 15:
            J = (max(norm(a+v, c-b), 3*t/2)+norm(b, v))/2
        elif d == 20:
            J = u * max(norm(j*a, j*c+w*t)
                        for j, w in ((1,1),(F(-1,3),1),(0,F(-1,2)),(0,0)))
            J += norm(b, v)/2
        else:
            J = (abs(a-t-b)+2*F(792,1000)*abs((a-t)/2+b))/3
        total -= f*J*root_bounds(F(1,d))[1]
    return total/8-tiny


def certificates():
    first = (280,260,20)
    second = (240,340,4,10,20,15,25,25,30,25)
    l = F(142,1000)
    assert bound(first)>l+tiny
    t = F(second[2], 20)
    for z in (l, F(1, 7)):
        upper = 7-30*z-12*root_bounds(z*(1-6*z))[0]+t*z
        assert bound(second)>upper+F(8, 100)


def run():
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    certificates()
    verify()
    print("Conductor 60. Short supports leave 50 tuples in five orders.")
