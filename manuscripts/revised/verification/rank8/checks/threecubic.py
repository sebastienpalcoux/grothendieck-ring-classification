"""Two fixed points. Cubic negative characters and the second rotation."""

from fractions import Fraction
from itertools import product
from math import gcd, isqrt


# Basis 1,r,sigma(r) for the real subfield at 7.  Here sigma is
# Frobenius at two.  The other two conjugates sum to -1-r.
def mul(x, y):
    a, b, c = x
    d, e, f = y
    return (a*d+2*b*e+c*f-b*f-c*e, a*e+b*d-c*f,
            a*f+c*d+b*e-c*f-b*f-c*e)


def scale(x, n):
    return tuple(n*i for i in x)


def sigma(x):
    a, b, c = x
    return a-c, -c, b-c


def rho(x):
    return sigma(sigma(x))


def trace(x):
    return 3*x[0]-x[1]-x[2]


def adj(x):
    return mul(sigma(x), rho(x))


def norm(x):
    return mul(x, adj(x))[0]


def divides(x, y):
    return all(z % norm(x) == 0 for z in mul(adj(x), y))


def inv(x):
    return scale(adj(x), Fraction(1, norm(x)))


def positive(bound):
    # 4(j^2-jk+k^2) >= 3 max(j^2,k^2), so this box suffices.
    for j, k in product(range(-bound, bound+1), repeat=2):
        a = 7*(j*j-j*k+k*k)
        if a >= bound**2:
            continue
        for t in range(1+(-1-j-k) % 3, bound+1, 3):
            if a >= t*t:
                continue
            x = ((t+j+k)//3, j, k)
            # The trace and second symmetric function are positive.
            if norm(x) > 0:
                yield x


def square_discriminants(c):
    n = c*c
    for b in range(9, n//4+5):
        delta = n*(n*b*b-4*n*n-4*b**3-27*n+18*b*n)
        if delta > 0 and isqrt(delta)**2 == delta:
            yield b


def run():
    assert [list(square_discriminants(c)) for c in (7, 9)] == [[14], [18]]
    G = (6, 3, 1)
    assert mul(G, (2, -1, 0)) == (7, 0, 0)
    y = mul(rho(G), rho(G))
    n = m = 0
    data = []
    for A in positive(111):
        n += 1
        z = mul(A, y)
        if any(b % 7 for b in z):
            continue
        F = tuple(b//7 for b in z)
        if any((a-b) % 2 for a, b in zip(F, G)):
            continue
        if not divides(G, F) or not divides(F, sigma(F)):
            continue
        m += 1
        s = trace(inv(F))
        if s >= 1:
            continue
        g = gcd(*F)
        choices = [x for x in range(3, g+1, 2) if g % x == 0]
        for f, l in product(choices, repeat=2):
            if f > l or s+Fraction(2, f)+Fraction(2, l) != 1:
                continue
            e = mul(F, rho(tuple(a+b for a, b in zip(inv(F), inv(G)))))
            R = trace(mul(mul(e, e), inv(F)))/2+Fraction(1, f)+Fraction(1, l)
            assert R.denominator != 1 or R > 8
            data.append((f, l, F, str(R)))
    assert (n, m, len(data)) == (33007, 18, 4)
    print("Two fixed points, cubic negative orbit:", n, m, sorted(data))


if __name__ == "__main__":
    run()
