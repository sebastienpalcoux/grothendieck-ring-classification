"""Two large irrational pairs in the golden field, no rational five.
The column calculations keep the actual mass and all equality cases.
"""
from collections import Counter
from fractions import Fraction as Q

from golden import root
from goldenwindow import coarse, N, valid
from goldcolumns import data, traces
from silverpower import complete

LOSS = Q(16, 10000)
ENERGY = Q(8, N)


def scalar(f, b):
    return valid(f, 1-sum(Q(1, g) for g in f), b)


def tens(row):
    f, b, p, d, t, V, W, U, Y = row
    assert d == 5 and f[p[0]] == 10
    if W != 1 or t[1] != t[2+p[0]] or t.count(t[1]) != 3 or b[p[0]] % 2:
        return
    x = 1-sum(Q(1, g) for g in f)
    q = 1-sum(Q(y, g) for y, g in zip(b, f))
    w = Q(b[p[0]]-1, 10)
    e, s, a = -w, x-w, q+w
    h = Q(3, 10000)
    # At the centers in this calculation each of s,w,d,e may vary by h.
    if (2*sum((Q(y, g))**2 for y, g in zip(b, f))+
            max(0, abs(a)-h)**2+max(0, abs(e)-h)**2 > 1):
        return
    assert any(max(0, abs(i*s+a)-(i+1)*h)**2+max(0, abs(i*w+e)-(i+1)*h)**2 >
               Q(C*C, 5)+LOSS for i, C in ((0, 1), (4, 3)))


def nines(f, b):
    x = 1-sum(Q(1, g) for g in f)
    q = 1-sum(Q(y, g) for y, g in zip(b, f))
    rhs = (root(Q(1, 5)+LOSS-q*q/2)+root(Q(9, 5)+LOSS-(4*x+q)**2/2))**2
    low = Q(1, 2)-Q(1, 8)-Q(1, 72)
    assert 2*low > x and 8*(2*low-x)**2 > rhs
    assert Q(8, 3)*(1-x)**2-Q(64, 72**2) > rhs


def run():
    print("Golden field, H at least 10^8 without five")
    W = coarse(False)
    special = {f for f, w, b in W if len(w) < 3}
    assert special == {(6, 6, 6, 6), (6, 6, 9, 9), (6, 6, 12, 12), (6, 6, 18, 18),
                       (4, 9, 9, 9), (8, 8, 8, 8)}
    for f, w, b in W:
        if len(w) > 2:
            continue
        if f[1] == 9:
            assert b == (2, 1, 1, 1)
        if f[0] == 6 and f[-1] != 6:
            assert all(d == -3 for g, h, d in w)
        if f[0] == 8:
            assert b[0] == Q(5, 2)
    nines((4, 9, 9, 9), (2, 1, 1, 1))
    R = list(data(W, test=scalar, finite=True, loss=LOSS, energy=ENERGY))
    count = Counter()
    out = []
    for row in R:
        f, b, p, d, t, V, W, U, Y = row
        assert f[0] == 4
        if p:
            count[f[p[0]], d] += 1
            if d == 5:
                tens(row)
            elif d == -3:
                assert f[p[0]] == 12 and b[p[0]] % 2
            else:
                assert d == 8 and f[p[0]] == 12 and t[2+p[0]] == t[2]
            continue
        for cols in complete((f, b, p, d, t, 2*V, 2*W, U, Y), traces, True):
            out.append((f, b))
            if f[1] == 8:
                assert f == (4, 8, 8, 16) and V == 5 and len(set(t)) == 1
                if b[0] == 0:
                    assert b == (0, 2, 2, 6)
                    assert any(u[2] == y[2] == 0 and u[7] == 2 and y[7] == 0 and y[0] == 1
                               for u, y in (cols[5], cols[6]))
                else:
                    assert b == (2, 0, 0, 8)
            elif f[-1] in (9, 16):
                assert f == (4, 9, 9, f[-1]) and b == (2, 1, 1, 1 if f[-1] == 9 else 4)
                assert V >= 3 and U == (1, 1, 0, 0, 2, 0, 0, 0) and Y == (1, 1, 0, 0, 0, 0, 0, 0)
                nines(f, b)
            else:
                assert f in ((4, 9, 9, 20), (4, 9, 9, 36))
                assert Y == (1, 1, 0, 0, 1, 0, 0, -1)
                if f[-1] == 36:
                    assert W == 1
    print("  nonrational pairs", sorted(count.items()))
    print("  final records", [(f, tuple(map(int, b)), n) for (f, b), n in sorted(Counter(out).items())])


if __name__ == "__main__":
    run()
