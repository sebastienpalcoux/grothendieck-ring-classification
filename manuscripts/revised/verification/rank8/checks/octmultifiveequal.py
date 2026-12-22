"""The angular bound for binary labels 5 and 3."""
from fractions import Fraction as Q
from octmultifivepairbound import (
    COND, MODE, SCALE, ROOT, EPS, lists, sign, lower_root, upper_energy
)

PROFILE = (256, 192, 64, 64, 192, 256, 0, 256, 0, 128, 128, 128, 128, 0, 256, 0, -96)
RAYS = tuple(lists(tuple(Q(a, 256) for a in PROFILE)))
CERT = (30000000, 0, 15000000, 1252500, 189975294, 45573555, 71243417, 109426560,
        15670476, 5561364, 4819566, 14286045, 10829965, 13184882, 8782861)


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
    a, b = [0, -1, 0, 0, -1, 0, 0], Q(124, 1000)
    x0, y0, c0, lo, x, y, t, c, *r = (Q(v, SCALE) for v in CERT)
    assert minimum(a, b, x0, y0, 1, c0) > lo + EPS
    assert Q(94, 1000) < lo < Q(1, 7)
    assert minimum(a, b, x, y, t, c, r) > max(
        upper_energy(z)+t*z for z in (lo, Q(1, 7)))+EPS
    assert Q(33, 100*240) < Q(371, 10000)**2
    assert Q(36, 100*48) < Q(867, 10000)**2
    if __name__ == "__main__":
        print("Binary labels 5 and 3. The sum exceeds 0.124.")


def run():
    from octmultifivecase import verify_all
    verify_all()
    print("Conductor 120, valuation six. At most 180 assignments remain.")


if __name__ == "__main__":
    run()
