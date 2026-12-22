"""The regular orbit at dyadic level eight in conductor sixty."""
from fractions import Fraction
from math import isqrt

from oct60twosupport import verify


def run():
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    bound = sum(Fraction(n, d * isqrt(k * 10**12)) * 10**6
                for n, d, k in ((5, 3, 15), (2, 3, 5), (2, 1, 60)))
    assert bound < Fraction(987, 1000)
    verify()
    print("Conductor 60. The regular orbit rules out eight more tuples.")


if __name__ == "__main__":
    run()
