"""Exact endpoints and finite square tests in the conductor-forty exclusion."""
from fractions import Fraction
from math import isqrt


def is_square(n):
    return n >= 0 and isqrt(n) ** 2 == n


def ising_square(a, b):
    """Whether (a+b sqrt(2))^2+4 is five times a square in Z[sqrt(2)]."""
    numerator = a * a + 2 * b * b + 4
    if numerator % 5 or a * b % 5:
        return False
    h = numerator // 5
    j = a * b // 5
    discr = h * h - 8 * j * j
    if not is_square(discr):
        return False
    v = isqrt(discr)
    for sign in (-1, 1):
        r, s = h + sign * v, h - sign * v
        if r % 2 == 0 and s % 4 == 0 and is_square(r // 2) and is_square(s // 4):
            return True
    return False


def main():
    a = Fraction(49997, 100000)
    x = Fraction(34185, 100000)
    h = Fraction(2884, 10000)
    j = Fraction(41834, 100000)
    y = Fraction(15812, 100000)
    assert a ** 2 < Fraction(200 ** 2, 4 * (200 ** 2 + 4))
    assert a > x and (a - x) ** 2 > Fraction(1, 40)
    assert Fraction(1, 5) - x ** 2 < h ** 2
    assert Fraction(7, 40) < j ** 2 and Fraction(1, 40) < y ** 2
    assert 4 * (h + y) ** 2 < Fraction(16, 20)
    assert 2 * (h + j) ** 2 < Fraction(4900, 4904)

    charged = [(a, b) for a in range(0, 70, 2) for b in range(0, 50, 5)
               if (70 - a) ** 2 > 2 * b * b and ising_square(a, b)]
    assert charged == [(4, 0), (6, 0)]
    small = []
    for r in range(2, 200, 2):
        for c in range(10, 200, 10):
            if r % 5 not in (1, 4):
                continue
            h = r * r + 2 * c * c + 4
            n = h * h - 8 * r * r * c * c
            if is_square(n) and 2 * h % isqrt(n) == 0:
                small.append((r, c))
    assert small == [(44, 30), (54, 40)]
    assert [v for v in small if ising_square(*v)] == [(54, 40)]
    print("Charged evaluations", charged)
    print("Dimension pairs", small, "with the required field only (54, 40)")


if __name__ == "__main__":
    main()
