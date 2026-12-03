"""Check the three quadratic codegree pairs in the absence of 5 +/- sqrt(5)."""
from fractions import Fraction as F
from itertools import combinations_with_replacement
from math import isqrt


def small_pairs():
    """A pair is encoded by its trace, difference divided by sqrt(5), and norm."""
    for trace in range(1, 115):
        for gap in range(1, isqrt(trace * trace // 5) + 1):
            if (trace - gap) % 2 or 5 * gap**2 > (114 - trace)**2:
                continue
            norm = (trace**2 - 5 * gap**2) // 4
            if norm > trace and trace**2 % norm == 0 and (trace, gap) != (10, 2):
                yield trace, gap, norm


def no_larger(trace, gap, other_trace, other_gap):
    """Compare the larger members by the sign of x+y*sqrt(5)."""
    x, y = other_trace - trace, other_gap - gap
    if x >= 0 and y >= 0:
        return True
    if x < 0 and y < 0:
        return False
    if x >= 0:
        return x*x >= 5*y*y
    return 5*y*y >= x*x


def profiles():
    for first, second in combinations_with_replacement(small_pairs(), 2):
        trace, gap, norm = first
        other_trace, other_gap, other_norm = second
        if first != second and (trace % 5 or other_trace % 5):
            continue
        mass = 1 - F(trace, norm) - F(other_trace, other_norm)
        budget = F(1, 5) - F(5*gap**2, norm**2) - F(5*other_gap**2, other_norm**2)
        if mass <= 0 or budget < 0:
            continue
        if budget >= mass**2:
            yield first, second, None
            continue
        # D = (1+u^n)/mass; u^n=(a+b*sqrt(5))/2 and u=(3+sqrt(5))/2.
        # The squared gap/mass ratio 5*b^2/(2+a)^2 strictly increases to 1.
        a, b = 3, 1
        while mass**2 * 5*b*b <= budget * (2+a)**2:
            perron_trace, perron_gap = (2+a)/mass, b/mass
            if perron_trace.denominator == perron_gap.denominator == 1:
                t, k = int(perron_trace), int(perron_gap)
                if (t % 5 == 0 and (t-k) % 2 == 0
                        and no_larger(trace, gap, t, k)
                        and no_larger(other_trace, other_gap, t, k)
                        and (t, k) not in (first[:2], second[:2])):
                    yield first, second, (t, k)
            a, b = (3*a + 5*b)//2, (a + 3*b)//2


if __name__ == '__main__':
    answer = list(profiles())
    assert answer == [((15, 3, 45), (15, 3, 45), None)]
    print(answer)
