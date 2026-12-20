"""Optional rational check of the three estimates at conductor fifteen.

The proof is independent of this script. Each spectral inequality is
concave in the reciprocal square root, so endpoints suffice.
"""
from fractions import Fraction as F
from itertools import product
from math import isqrt


def upper_sqrt(q, scale=10**10):
    return F(isqrt(int(q * scale**2)) + 1, scale)


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def run():
    two = [(1, 1), (F(-1, 2), 1), (0, -1)]
    three = [(1, 1), (F(-1, 3), 1), (0, F(-1, 2))]
    roots = [F(223606, 10**5), F(223607, 10**5)]
    assert roots[0]**2 < 5 < roots[1]**2
    vertices = [(s*a*j/r, -s*b*j/r, -s*a*k/r)
                for (a, b), (j, k), s, r in
                product(two, three, [-1, 1], roots)]
    for lam, weights, min_thou, lower_thou in [
        (0, [200, 190, 117, 47, 115], 2, 582),
        (2, [110, 100, 48, 10, 40], 4, 981),
        (4, [280, 280, 169, 26, 120], 9, 767)
    ]:
        l, n, xi, theta, rho = [F(i, 100) for i in weights]
        h = max(F(1)-F(lam, 2), F(0))
        L = [l, n, 1]
        B = [-l-h, -n-h/2, -F(lam, 2)]
        low = min(dot(L, t)+xi-(dot(B, t)-rho)**2/(8*theta)
                  for t in vertices)
        assert low > F(min_thou, 1000)
        cost = 2 * upper_sqrt(max(F(9, 4), l*l + n*n)/15)
        err = F(1, 10**7) + 2*abs(B[0])/10**6 + 2*abs(B[1])*upper_sqrt(F(8, 10**6))
        value = (23*l/36 + 8*n/9 + F(3*lam, 8) + 1 - F(lam, 2)
                 - 11*h/36 - xi - theta - cost - err)
        assert value > F(lower_thou, 1000)
        print("lambda", lam, "margin >", F(min_thou, 1000),
              "4W + lambda u >", F(lower_thou, 1000))


if __name__ == "__main__":
    run()
