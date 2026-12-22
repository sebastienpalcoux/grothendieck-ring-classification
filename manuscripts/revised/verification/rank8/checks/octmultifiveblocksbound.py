"""Exact contact bound for t=13/16 in octmultifiveblocks.cc."""
from fractions import Fraction as Q
from octmultifivepairbound import EPS, SCALE, lists, upper_energy
from octmultifivecontactbound import bound


def verify():
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    profile = [Q(z, 16) for z in
               (13, 16, 0, 12, 4, 8, 8, 16, 0, 8, 8, 16, 0, -8, 12, 0, -6)]
    t, v = profile[0], profile[-3]
    # Build the two-level lists and change just the mass on the
    # third list at five, the only occurrence of v.
    template = profile.copy()
    template[-3] = 2*t - 1
    data = list(lists(template))
    i, mass, rays = data[-1]
    assert i == 6 and mass == 1 - t and rays[0][:2] == (0, 1)
    data[-1] = (i, t-v, rays)
    lo = Q(1350105, SCALE)
    assert bound(data, 0, 0, Q(3, 2), Q(3, 4), 1, Q(-3712311, SCALE)) > lo + EPS
    x, y, z, c, *r = [Q(a, SCALE) for a in
                      (91476888, 92252870, 35753943, -16675150, 4835633,
                       12162374, 6655565, 8424742, 8260993, 20611752, 11373666)]
    lower = bound(data, 0, 0, x, y, z, c, r)
    assert lower > max(upper_energy(u) + z*u for u in (lo, Q(1, 7))) + EPS
    return True


def run():
    verify()
    print('Contact at three verified for t=13/16')


if __name__ == '__main__':
    run()
