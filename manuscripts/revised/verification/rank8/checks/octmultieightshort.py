"""Bounds on the short groups at conductor eight, q=32 and j=2."""
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path


def certificates():
    import octmultieightunit
    from octmultifivepairbound import (COND, MODE, lists, sign, ROOT,
                                       lower_root, upper_energy)
    octmultieightunit.certificates()

    def lo(d):
        return Q(isqrt(10**12 // d), 10**6)

    def hi(d):
        return lo(d) + Q(1, 10**6)

    x = Q(7, 50)
    b = (x*(1 - hi(12) - hi(60) - hi(40) - hi(24)/2 - hi(120)
            - Q(3, 8)*hi(5))
         + Q(3, 8)*lo(5)*(1 - hi(8) - hi(24))
         - Q(3, 40) - x*x/4)
    assert b > Q(3, 1000)
    assert Q(15, 8*24) < Q(285, 1000)**2
    for a, c in ((12, 4), (8, 16)):
        profile = (32, 32-a, a, 32-c, c, 16, 16, 16, 16,
                   32, 0, 32, 0, -16, 32, -16, 0)
        data = list(lists(tuple(Q(u, 32) for u in profile)))

        def minimum(x, y, h, w=0, r=(0,)*7, t=0, gram=False):
            v = x + y + h + w*sum(2*u-u*u for u in r) - 3*t*t
            for k, mass, rays in data:
                assert mass >= 0
                l, d = MODE[k], COND[k]
                u = x - w*sum(sign(l, g)*z*z for g, z in enumerate(r, 1))
                u += 6*t*(l == 2)
                v0 = y + 2*w*sum(sign(l, g)*z for g, z in enumerate(r, 1))
                values = []
                for p, q, z in rays:
                    f = u*p + v0*q + h*z
                    root = lower_root(d) + (Q(1, ROOT) if f < 0 else 0)
                    values.append((f*root - (gram and l == 2)*p*p)/d)
                v += mass*min(values)
            return v

        left, right = Q(128, 1000), Q(1, 7)
        assert minimum(Q(3, 2), Q(3, 4), 1) > 8*left + Q(1, 1000)
        x, y, h, w, t = (Q(k, 100) for k in (88, 42, 48, 8, -14))
        r = [Q(k, 100) for k in (44, 104, 158, 96, 83, 103, 124)]
        v = minimum(x, y, h, w, r, t, True)
        assert v > 8*max(w*upper_energy(z) + h*z for z in (left, right)) + Q(6, 1000)


def check(output):
    assert output.splitlines() == [
        'unit classes 32768 with odd projections 32768 reduction at eight 512',
        'q 16 unit subgroup 32768',
        'Short 562 264199',
        'Signed 37736 35216 84',
        'Cases 2529 10110 2137 6096 3720 16 1680 1260 7668',
    ], output

def verify():
    import os
    from subprocess import run as execute, PIPE
    from tempfile import TemporaryDirectory
    import octmultisparse
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    certificates()
    source = Path(__file__).resolve().with_suffix('.cc')
    path = octmultisparse.records(2)
    with TemporaryDirectory() as d:
        exe = Path(d)/source.stem
        execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
                 str(source), "-o", str(exe)], check=True)
        result = execute([str(exe), str(path)], cwd=source.parent,
                         text=True, stdout=PIPE, check=True)
        check(result.stdout)


def run():
    verify()
    print("Conductor 120. Checked the nine profiles for the short orbits.")


if __name__ == '__main__':
    run()
