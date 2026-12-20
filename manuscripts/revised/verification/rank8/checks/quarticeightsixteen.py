"""The local Fourier entries beside four and eight in conductor sixteen."""
from fractions import Fraction as F
from itertools import product
from math import isqrt


# l, n, r, alpha, beta, Re gamma, Im gamma, Re delta, Im delta, q, f^2.
WEIGHTS = (
    (6, 3, 3, -1, 2, 2, 2, 2, -1, 4, 17),
    (3, 0, 0, 1, -2, 1, -1, -1, 2, 2, 5),
    (3, 0, 2, -1, -2, 1, 1, -2, -1, 2, 5),
    (6, 3, 0, 2, 2, 2, 0, 2, 0, 4, 16),
    (6, 3, 4, -2, 2, 2, 2, 2, 2, 4, 20),
    (6, 3, 0, 2, 2, 2, -4, 1, -3, 4, 34),
    (15, 0, 8, -3, -10, 5, 5, -8, -6, 10, 109),
)


def check_support():
    for l, n, r, a, b, c, d, e, g, q, ff in WEIGHTS:
        for (i, j), z in product([(1, 1), (F(-1, 3), 1), (0, F(-1, 2))],
                                  [1, F(-1, 5)]):
            u, v = i*z, j*z
            assert abs(l*u-r*v-a) <= q and abs(2*n*u-b) <= q
            assert (l*u-c)**2 + (r*v-d)**2 <= ff
            assert (2*n*u-e)**2 + g**2 <= ff


def pairs(k, bound):
    step = 2**(8-k)
    for c, e in product(range(-bound, bound+1, step), repeat=2):
        if (c-e) % 4 == 0 and c*c+e*e <= bound**2:
            yield c, e


def entries(k):
    L = []
    for (c, e), (u, v) in product(pairs(k, 8), pairs(k, 16)):
        p, q = 4*(c*c+e*e), u*u+v*v
        t = 256-p-q
        if t >= 0 and t*t >= 4*p*q:
            L.append((c, e, u, v))
    step = 2**(7-k)
    for b in range(-8, 9, step):
        if b % (2*step) == 0:
            continue
        for j in range(-16, 17, 2*step):
            if 2*abs(b)+abs(j) <= 16:
                for w in L:
                    yield b, j, *w


# Lower bound for 320 times the excess before the 10^{-7} error.
SCALE = 10**7
PI = isqrt(2*SCALE**2)
X = isqrt(2*SCALE**2 + PI*SCALE)
Z = isqrt(2*SCALE**2 - (PI+1)*SCALE)


def excess(row, w):
    b, j, c, e, u, v = row
    l, n, r, a, t, g, h, d, m, q, ff = w
    A = -16*q + 2*a*b + t*j
    B = 2*(g*c+h*e) + d*u+m*v
    C = 2*(g*e-h*c) + d*v-m*u
    lower = (160*(l+n) + 32*r)*SCALE - 160*(isqrt(ff*SCALE**2)+1)
    return lower + 5*sum(k*x + 2*min(0, k) for k, x in [(A, PI), (B, X), (C, Z)])


def run():
    check_support()
    for k in (6, 7):
        n = [0]*len(WEIGHTS)
        for row in entries(k):
            for i, w in enumerate(WEIGHTS):
                if excess(row, w) > 320*SCALE//10**5:
                    n[i] += 1
                    break
            else:
                raise AssertionError((k, row))
        print(k, sum(n), n)


if __name__ == "__main__":
    run()
