"""Rational interval checks for the contact and second-rotation bounds."""
from fractions import Fraction as Q
from pathlib import Path
from octmultifivepairbound import (COND, MODE, SCALE, ROOT, EPS, lists,
                                    sign, lower_root, upper_energy)


def bound(data, d0, threshold, x, y, t, c, r=(0,)*7):
    if d0:
        assert c >= 0
    val = x + y + t + sum(2*w - w*w for w in r) - c*threshold
    for i, mass, rays in data:
        assert mass >= 0
        if not mass:
            continue
        m = MODE[i]
        d = COND[i]
        a = x - sum(v*v*sign(m, g) for g, v in enumerate(r, 1))
        b = y + sum(2*v*sign(m, g) for g, v in enumerate(r, 1))
        values = []
        for h, (p, w, z) in enumerate(rays):
            f = a*p + b*w + t*z
            radical = lower_root(d) + (Q(1, ROOT) if f < 0 else 0)
            v = f*radical/d
            if not d0 and d == 8:
                j = (1, Q(-1, 3), 0)[h//2]
                v += c*j*(1 if rays[0][0] else -1)
            if d0 == d:
                v -= c*w
            values.append(v)
        val += mass * min(values)
    return val / 8


def check_line(row):
    d, threshold = row[0], Q(row[1], 10**6)
    assert (d == threshold == 0) or (d in COND and -1 <= threshold <= 1)
    profile = tuple(Q(a, 256) for a in row[2:19])
    if not d:
        assert profile[5] == profile[6] == Q(1, 2)
    data = list(lists(profile))
    x, y, c, lo = (Q(v, SCALE) for v in row[19:23])
    assert bound(data, d, threshold, x, y, 1, c) > lo + EPS
    n = row[23]
    assert n >= 0 and len(row) == 24 + n*12
    assert all(abs(k) <= 10**6*SCALE for k in row)
    if not n:
        assert lo > Q(1, 7)
        return
    assert Q(94, 1000) <= lo < Q(1, 7)
    for l in range(n):
        pos = 24 + l*12
        hi, x, y, t, c, *r = (Q(k, SCALE) for k in row[pos:pos+12])
        if l + 1 == n:
            hi = Q(1, 7)
        assert lo < hi <= Q(1, 7)
        b = bound(data, d, threshold, x, y, t, c, r)
        assert b > max(upper_energy(z) + t*z for z in (lo, hi)) + EPS
        lo = hi


def verify():
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    rows = Path(__file__).with_name('octmultifivecontact.txt').read_text().splitlines()
    for row in rows:
        check_line(list(map(int, row.split())))
    assert len(rows) == 25
    return len(rows)


def run():
    print('Contact and second-rotation certificates', verify())


if __name__ == '__main__':
    run()
