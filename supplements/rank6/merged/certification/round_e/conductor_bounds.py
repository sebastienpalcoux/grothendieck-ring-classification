"""Check the single slope-two estimate on all sixteen candidate sextic fields."""
from fractions import Fraction
from math import isqrt, lcm


def square_root_ceiling(numerator, denominator, scale=10_000):
    scaled = numerator * scale**2
    k = isqrt(scaled // denominator)
    return Fraction(k + (denominator * k**2 < scaled), scale)


def numerator_squared(conductor, twice_real):
    if conductor % 2 == 0:
        return 4
    return max(5 + 2 * twice_real, 2 - twice_real, 1)


def main():
    rows = {5: (7, 9, 13, 19), 8: (7, 9, 13), 13: (7, 9, 13),
            17: (7, 9), 29: (7,), 37: (7,), 40: (7,), 41: (7,)}
    # The real cubic character at two is nontrivial iff 2 is not a cube.
    for b in {value for row in rows.values() for value in row}:
        assert 2 not in {pow(x, 3, b) for x in range(b)}

    thresholds = {5: 2840, 8: 2552, 13: 2984, 17: 2356,
                  29: 2054, 37: 1968, 40: 1866, 41: 1984}
    excluded = set()
    for d, candidates in rows.items():
        sign = 0 if d % 2 == 0 else (1 if d % 8 == 1 else -1)
        bounds = []
        for b in candidates:
            modes = [(d, 2 * sign, 1), (b, -1, 2), (lcm(d, b), -sign, 2)]
            upper = sum(m * square_root_ceiling(numerator_squared(f, c), f)
                        for f, c, m in modes)
            if (d, b) != (5, 7):
                assert upper < Fraction(thresholds[d], 1000), (d, b, upper)
                excluded.add((d, b))
                bounds.append(upper)
        print(d, max(bounds))
    lower = 3 - Fraction(12, 10**8) - 6 * square_root_ceiling(6, 10**8, 10**8)
    assert len(excluded) == 15 and lower > Fraction(2998, 1000)
    print("Verified 15 exclusions among 16 candidate pairs.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    main()
