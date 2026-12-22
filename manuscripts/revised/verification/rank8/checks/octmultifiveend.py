"""Angular and contact estimates for the final profile at valuation six."""
from fractions import Fraction as Q
from octmultifiveangularbound import (
    SCALE, EPS, TANGENT, TESTS, minimum, upper_energy,
)


def verify():
    # The binary modes run in order 1,5,2,6,3,7,4.
    for modes, bound, data in (
        ((4,), 174, (10255, 10225, 10240)),
        ((3,), 120, (10240, 10210, 10240)),
        ((3, 4), 330, (10255, 10225, 10240)),
        ((0, 2, 4), 435, (10255, 10225, 10240)),
    ):
        a = [-int(i in modes) for i in range(7)]
        x, y, c = (Q(v, 10) for v in data)
        assert minimum(a, Q(bound, 1000), x, y, 1, c) > Q(1, 7) + EPS

    weight = (3, 1, 3, Q(6, 5), 1, 1, Q(10, 9))
    budget = Q(163, 720) + Q(1, 200)
    a = [-2*w*q for w, q in zip(weight, TANGENT)]
    b = budget + sum(w*q*q for w, q in zip(weight, TANGENT))
    x0, y0, c0, lo, x, y, t, c, *r = (Q(v, SCALE) for v in TESTS[-1])
    assert Q(94, 1000) < lo < Q(1, 7)
    assert minimum(a, b, x0, y0, 1, c0) > lo + EPS
    assert minimum(a, b, x, y, t, c, r) > max(
        upper_energy(z)+t*z for z in (lo, Q(1, 7)))+EPS


def run():
    from octmultifivecase import verify_all
    verify_all()
    print("Conductor 120. The final profile excludes dyadic valuation six.")


if __name__ == "__main__":
    run()
