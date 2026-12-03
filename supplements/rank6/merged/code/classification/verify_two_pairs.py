"""Discriminant-twelve enumeration for two irrational codegree pairs."""
from fractions import Fraction as F
from itertools import combinations
from math import isqrt

CONDUCTOR = 12


def bounded_pairs(cap):
    """Return all possible (trace, gap/sqrt(12), norm) of height at most cap."""
    for trace in range(CONDUCTOR, 2*cap, CONDUCTOR):
        for gap in range(1, isqrt(trace**2 // CONDUCTOR) + 1):
            four_norm = trace**2 - CONDUCTOR * gap**2
            norm = four_norm // 4
            if (four_norm % 4 == 0 and norm > trace and trace**2 % norm == 0
                    and (2*cap - trace)**2 >= CONDUCTOR * gap**2):
                yield trace, gap, norm


def finite_profiles():
    for first, second in combinations(bounded_pairs(336), 2):
        t, k, n = first
        m, h, v = second
        mass = 1 - F(t, n) - F(m, v)
        if mass <= 0 or F(12*k*k, n*n) + F(12*h*h, v*v) > F(1, 12):
            continue
        for a in range(3, int(2/mass) + 1):
            if F(1, a) >= mass:
                continue
            b = 1 / (mass - F(1, a))
            if b.denominator != 1 or b > 336:
                continue
            b = int(b)
            if ((a, b) == (3, 3) or
                    (a != b and all(isqrt(d*a*b)**2 != d*a*b for d in (1, 6)))):
                continue
            yield a, b, first, second


def exceptional_profiles():
    for a, b, cap in ((3, 8, 32), (4, 4, 45)):
        s = 1 - F(1, a) - F(1, b)
        for pair in bounded_pairs(cap):
            trace, gap, norm = pair
            mass = s - F(trace, norm)
            budget = F(1, 12) - F(12*gap**2, norm**2)
            if mass <= 0 or budget < 0:
                continue
            if mass**2 <= budget:
                yield a, b, pair, mass
                continue
            # D=(1+u^n)/mass; u^n=(t+k*sqrt(12))/2 and u=2+sqrt(3).
            t, k = 4, 1
            while mass**2 * 12*k*k <= budget * (2+t)**2:
                perron_trace, perron_gap = (2+t)/mass, k/mass
                if perron_trace.denominator == perron_gap.denominator == 1:
                    v, w = int(perron_trace), int(perron_gap)
                    if v % 12 == 0 and (v >= 672 or 12*w*w > (672-v)**2):
                        yield a, b, pair, (v, w)
                t, k = (4*t + 12*k)//2, (t + 4*k)//2


if __name__ == '__main__':
    finite = list(finite_profiles())
    exceptional = list(exceptional_profiles())
    assert finite == [(4, 4, (24, 4, 96), (216, 60, 864))]
    assert exceptional == [(4, 4, (24, 4, 96), F(1, 4))]
    print(finite, exceptional)
