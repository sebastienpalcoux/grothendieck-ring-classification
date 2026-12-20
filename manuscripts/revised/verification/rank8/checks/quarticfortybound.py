"""Optional exact-rational arithmetic for conductor forty, x >= 17."""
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
    roots = [F(2828427, 10**6), F(2828428, 10**6)]
    assert roots[0]**2 < 8 < roots[1]**2
    vertices = [tuple(s*i/r for i in v)
                for v, s, r in product([(1, 0, -1), (F(-1, 3), 0, -1), (0, 2, 0)], [-1, 1], roots)]
    for lam, weights, margin_mil, lower_mil in [
        (F(0), [2383, 830, 644, 337, 551], 680, 540500),
        (F(4, 3), [2778, 928, 682, 198, 575], 530, 767300),
        (F(4), [3860, 1330, 1020, 210, 580], 2200, 802200)
    ]:
        l, n, xi, theta, rho = [F(i, 1000) for i in weights]
        h = max(1-lam/2, F(0))
        L = [l, n, 1]
        B = [-l-h, -n-h/2, -lam/2]
        low = min(dot(L, t)+xi-(dot(B, t)-rho)**2/(8*theta)
                  for t in vertices)
        assert low > F(margin_mil, 10**6)

        def m5(l):
            return max(abs(a*(l*j-k)-n*b*j) for (a,b),(j,k) in product(two,three))

        if lam == 0:
            assert m5(l + F(9, 5)) <= m5(l) + F(9, 10)
        m40 = max(l + 1, abs(1-l/3), 1, 2*n)
        assert m40 == l + 1
        cost = upper_sqrt(m5(l)**2/5) + upper_sqrt(m40**2/40)
        value = 5*l/8 + 3*n/4 + F(5, 8) - xi - theta - cost - F(1, 10**7)
        assert value > F(lower_mil, 10**6)
        if lam == 0:
            assert value - 2*abs(B[0])/4000 - 2*abs(B[1])*upper_sqrt(F(8, 4000)) > F(41, 100)
        print("lambda", lam, "margin >", F(margin_mil, 10**6),
              "value before pair errors >", F(lower_mil, 10**6))

    lower = [F(64, 1000), F(95, 1000), F(108, 1000)]
    rem = F(374, 1000) - sum(lower)
    for i in range(3):
        a,b,c = [v + (i == j)*rem for j,v in enumerate(lower)]
        assert a*b*c > F(13, 10000)
    assert F(251, 1000)**2 < 49 * F(13, 10000)
    assert F(7, 4)*F(422, 1000)*F(133,100)*F(33,100)<F(325,1000)


if __name__ == "__main__":
    run()
