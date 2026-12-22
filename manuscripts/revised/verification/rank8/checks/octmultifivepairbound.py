"""Exact angular bounds for the paired conductor-120 calculation."""
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path

MODE = (1, 5, 2, 6, 3, 7, 4)
COND = (12, 60, 8, 40, 24, 120, 5)
SCALE = 10**7
ROOT = 10**18
EPS = Q(1, 10**8)


def lower_root(x):
    return Q(isqrt(int(x * ROOT**2)), ROOT)


def upper_energy(x):
    return 7 - 30*x - 12*lower_root(x * (1 - 6*x))


def sign(m, g):
    return (-1)**bin(m & g).count('1')


def lists(profile):
    t, y8, v, x8, r = profile[0], *profile[-4:]
    assert 2*t - v == 1
    for i, d in enumerate(COND):
        if d != 5:
            a, b = profile[2*i + 1:2*i + 3]
            assert a + b == 1
        if d % 3 == 0:
            yield i, a, [(s, 0, 0) for s in (1, -1)] + [
                (0, 0, Q(3*s, 2)) for s in (1, -1)]
            yield i, b, [(0, 2, 0), (0, -2, 0)]
            continue
        if d == 5:
            pairs = [((t + 2*r)/3, 1, -1),
                     (2*(t - r)/3, Q(-1, 2), -1), (1-t, 0, 1)]
        else:
            # At 40 the signed expectations are immaterial since
            # multiplication of every triple by -1 is allowed.
            x, y = (x8, y8) if d == 8 else (0, 0)
            pairs = [((a + s*x)/2, s, 0) for s in (1, -1)] + [
                ((b + s*y)/2, 0, s*(2 if d == 8 else -2)) for s in (1, -1)]
        for weight, x, y in pairs:
            yield i, weight, [(u*j*x, u*j*y, u*k*x*(1 if d == 40 else -1))
                for j, k in ((1, 1), (Q(-1, 3), 1), (0, Q(-1, 2)))
                for u in (1, Q(-1, 5) if d == 8 else -1)]


def bound(data, target, groups, x, y, t, u=0, r=(0,)*7, weights=None):
    if weights is None:
        weights = {}
    val = x + y + t + sum(2*v - v*v for v in r)
    if u:
        val -= max(sum(u*u/(4*weights[i][0]) for i in group)
                   for group in groups)
    val -= sum(lam*q*q for lam, q in weights.values())
    for i, mass, rays in data:
        assert mass >= 0
        if not mass:
            continue
        m = MODE[i]
        d = COND[i]
        lam, q = weights.get(i, (0, 0))
        a = x - sum(v*v*sign(m, g) for g, v in enumerate(r, 1))
        b = y + sum(2*v*sign(m, g) for g, v in enumerate(r, 1))
        a += 2*lam*q - (u if i in target else 0)
        values = []
        for p, w, z in rays:
            f = a*p + b*w + t*z
            radical = lower_root(d) + (Q(1, ROOT) if f < 0 else 0)
            values.append((f*radical - lam*p*p)/d)
        val += mass * min(values)
    return val / 8


def check_line(row):
    mask, profile = row[0], tuple(Q(a, 256) for a in row[1:18])
    target = [i for i in range(2, 6) if profile[2*i + 2] != 0]
    assert len(target) == 2 and all(profile[2*i + 2] == Q(1, 2) for i in target)
    mode, mask = divmod(mask, 256)
    assert mode in (0, 1, 2)
    delta = MODE[target[0]] ^ MODE[target[1]]
    if mode:
        target, delta = (target[mode-1],), 0
    labels = [i for i, m in enumerate(MODE) if mask >> m & 1]
    assert labels and sum(1 << MODE[i] for i in labels) == mask
    groups = set()
    for i in labels:
        g = tuple(j for j, m in enumerate(MODE) if m in (MODE[i], MODE[i] ^ delta))
        assert set(g) <= set(labels) and not set(g) & set(target)
        groups.add(g)
    data = list(lists(profile))
    x0, y0, lo = (Q(v, SCALE) for v in row[18:21])
    assert Q(94, 1000) <= lo < Q(1, 7)
    assert bound(data, target, groups, x0, y0, 1) > lo + EPS
    n = row[21]
    assert n >= 1
    width = 12 + 2*len(labels)
    assert len(row) == 22 + width*n
    for l in range(n):
        pos = 22 + l*width
        hi, x, y, t, u, *v = (Q(k, SCALE) for k in row[pos:pos+width])
        if l + 1 == n:
            hi = Q(1, 7)
        assert lo < hi <= Q(1, 7) and u >= 0
        weights = dict(zip(labels, zip(v[7::2], v[8::2])))
        assert all(lam > 0 or lam == u == 0 for lam, _ in weights.values())
        b = bound(data, target, groups, x, y, t, u, v[:7], weights)
        assert b > max(upper_energy(z) + t*z for z in (lo, hi)) + EPS
        lo = hi
    assert all(abs(k) <= 10**6*SCALE for k in row)


def verify():
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    rows = Path(__file__).with_name('octmultifivepair.txt').read_text().splitlines()
    for row in rows:
        check_line(list(map(int, row.split())))
    assert len(rows) == 104
    return len(rows)


def run():
    print('Angular certificates', verify())


if __name__ == '__main__':
    run()
