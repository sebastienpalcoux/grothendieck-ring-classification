"""Fixed angular certificates for the two nonzero signed moments."""
from fractions import Fraction as F
from oct60base import norm, root_bounds, tiny, transform
from oct60twosupport import verify


def bound(row):
    x, y, t, L, M, N, *r = (F(v, 100000) for v in row)
    r = r or [F(0)]*7
    A = [-a*a for a in r]
    B = [2*a for a in r]
    total = x+y+t+sum(A)+sum(B)
    assert t > 0 and len(A) == 7 and L >= 0
    assert bool(L) != bool(M or N)
    k = root_bounds(F(1, 2))[1]
    u = F(3, 4)
    for d, m, n, f in ((12,0,1,1),(15,1,0,2),(20,1,1,2),(5,2,0,1),(60,2,1,1)):
        a, c = transform(x, A, m, n)
        b, v = transform(y, B, m, n)
        if d == 12:
            J = u*max(abs(a-L), abs(-a/5-L), 3*t/2) + k*L + 3*abs(b)/10
        elif d == 60:
            J = u*max(abs(a), 3*t/2) + abs(b)/2
        elif d == 15:
            def cost(z):
                return max(norm(z*a+v, z*c-b), 3*abs(z)*t/2)
            J = (cost(1)+2*cost(F(-1, 2)))/3
        elif d == 20:
            J = u * max(norm(g*j*a-M, g*(j*c+w*t)-N)
                        for g in (1, F(-1, 7))
                        for j, w in ((1,1),(F(-1,3),1),(0,F(-1,2)),(0,0)))
            J += k*norm(M, N)+norm(b, v)/3
        else:
            J = (abs(a-t-b)+2*abs((a-t)/2+b))/3
        total -= f*J*root_bounds(F(1,d))[1]
    return total/8-tiny


def certificates():
    for l, first, second in (
        (12997, (329650,229650,100000,131860,0,0),
         (1410341,1559766,550172,508778,0,0,
          47940,145015,102265,100953,103702,103251,103637)),
        (13060, (329650,229650,100000,0,109885,34777),
         (1412635,1612706,527440,0,456036,146367,
          45556,143236,104744,100823,101284,106525,102599))):
        l = F(l, 100000)
        assert bound(first)>l+tiny
        t = F(second[2], 100000)
        for z in (l, F(1, 7)):
            upper = 7-30*z-12*root_bounds(z*(1-6*z))[0]+t*z
            assert bound(second)>upper+F(1, 10000)


def run():
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    certificates()
    verify()
    print("Conductor 60. Quantized contact norms leave 132 tuples in nine orders.")
