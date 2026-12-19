"""Two fixed points. Cubic dimension with rational complementary codegrees."""

from fractions import Fraction as Q
from math import isqrt
from cubic import Cubic, divisors


def v(n):
    return (n & -n).bit_length()-1


def thirty_one():
    # Only the least trace pair (8,16) remains at this conductor.
    c = 31
    for C in (1, c, c*c):
        L = 0
        while True:
            L += 16
            if L**3 >= 35000000*C:
                break
            if L**3 % (C*c*c):
                continue
            A = 5*L//16
            for B in range(C, A*A//3+1, C):
                if B*B <= 3*A*C or (B*B-3*A*C) % (C*L):
                    continue
                if (A*A*B-9*A*C) % (C*L):
                    continue
                d = B*B*(A*A-4*B)+(18*A*B-4*A**3-27*C)*C
                if d > 0 and isqrt(d)**2 == d and isqrt(d) % c == 0:
                    yield L, A, B, C


def counts(c):
    field = Cubic(c)
    pairs = []
    n = 0
    for Z, A, B, C, g in field.shapes(400):
        if A % 2 == 0 or g % 8:
            continue
        for L in divisors(g):
            if L % 8 or L <= 2*A or L**3 % (C*c*c) or c*(A*A-3*B) > L*L:
                continue
            delta = 1 if C == 1 else field.p
            if L % delta:
                continue
            multiple = L//delta
            for f in divisors(multiple):
                if f < 3 or v(f) >= v(L):
                    continue
                rest = Q(1, 2)-Q(A, L)-Q(1, f)
                if rest.numerator != 1:
                    continue
                h = rest.denominator
                if multiple % h or v(h) != v(L):
                    continue
                n += 1
                if v(f) == 1 and f % 6:
                    continue
                t = 2*(L**3//C)*f*h
                if isqrt(t)**2 == t:
                    pairs.append((Z, L, f, h))
    return n, pairs


def run():
    assert not list(thirty_one())
    print("Two fixed points, cubic conductor 31: no polynomials")
    for c in (7, 9, 13, 19):
        n, pairs = counts(c)
        print("Two fixed points, rational complement:", c, n, pairs)
        assert not pairs


if __name__ == "__main__":
    run()
