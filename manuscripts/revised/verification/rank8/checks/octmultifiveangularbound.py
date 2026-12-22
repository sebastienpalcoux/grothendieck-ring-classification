"""Weighted angular bound at conductors twelve and eight."""
from fractions import Fraction as Q
from octmultifivepairbound import (
    COND, MODE, SCALE, ROOT, EPS, lists, sign, lower_root, upper_energy
)

PROFILE = (256, 128, 128, 256, 0, 128, 128, 256, 0, 256, 0, 128, 128, 0, 256, 0, -96)
RAYS = tuple(lists(tuple(Q(a, 256) for a in PROFILE)))
TANGENT = tuple(Q(k, 10**6) for k in (119374, 129099, 117818, 158114, 204124, 45644, 225827))
WEIGHT = (3, 1, 3, 1, 1, 1, Q(10, 9))
TESTS = (
    (30000000, 0, 15000000, 1247376,
     175126352, 45958260, 72914222, 109802615,
     7631800, 6219688, 10005971, 8508078, 9513784, 9155328, 19659400),
    (30000000, 0, 15000000, 1248339,
     174043634, 46059754, 72601434, 106223741,
     7262210, 6541336, 10015786, 8500269, 9178373, 9511168, 19659400),
    (65108900, 0, 69960656, 1247484,
     431358675, 45955404, 72879171, 510801225,
     7591181, 6253534, 10009436, 8505318, 9475669, 9191483, 19659400),
)


def minimum(coeff, target, x, y, t, multiplier, r=(0,)*7):
    assert multiplier >= 0
    val = x+y+t+sum(2*z-z*z for z in r) - multiplier*target
    for i, mass, rays in RAYS:
        if not mass:
            continue
        m, d = MODE[i], COND[i]
        a = x - sum(z*z*sign(m, g) for g, z in enumerate(r, 1)) + multiplier*coeff[i]
        b = y + sum(2*z*sign(m, g) for g, z in enumerate(r, 1))
        def form(p, w, u):
            f = a*p + b*w + t*u
            return f*(lower_root(d)+(Q(1, ROOT) if f < 0 else 0))/d
        val += mass*min(form(*ray) for ray in rays)
    return val/8


def verify():
    tests = [
        ([-1, 0, 0, 0, 0, 0, 0], Q(119, 1000)),
        ([0, 0, -1, 0, 0, 0, 0], Q(92, 1000)),
        ([-2*w*q for w, q in zip(WEIGHT, TANGENT)],
         Q(163, 720) + sum(w*q*q for w, q in zip(WEIGHT, TANGENT)))
    ]
    assert sum(Q(1, k) for k in (24, 60, 36, 40, 24, 240)) + Q(10, 9*16) == Q(163, 720)
    for (a, b), data in zip(tests, TESTS):
        x0, y0, c0, lo, x, y, t, c, *r = (Q(v, SCALE) for v in data)
        assert Q(94, 1000) < lo < Q(1, 7)
        assert minimum(a, b, x0, y0, 1, c0) > lo + EPS
        assert minimum(a, b, x, y, t, c, r) > max(
            upper_energy(z)+t*z for z in (lo, Q(1, 7)))+EPS
    if __name__ == '__main__':
        print('Weighted angular tests', len(TESTS))


if __name__ == '__main__':
    verify()
