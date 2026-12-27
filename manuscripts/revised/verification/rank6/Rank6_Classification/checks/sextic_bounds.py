"""Exact rational bounds for the full-degree argument, independent of the model list.

Every square-root approximation is an *upper* bound on a nonnegative
quantity being subtracted. The group of sixth roots is represented exactly.
"""

from fractions import Fraction as Q
from functools import lru_cache
from math import gcd, isqrt, lcm, prod

if not __debug__:
    raise RuntimeError("Run without -O. The checks use assertions.")


@lru_cache(None)
def up(x):
    assert x >= 0
    n = 10**10
    u = int(x * n * n)
    y = isqrt(u)
    return Q(y + (y * y < x * n * n), n)


def conductors(n, modulus):
    # Distinct primes equal to one modulo the given modulus.
    if n == 1:
        return True
    for p in range(2, isqrt(n) + 1):
        if n % p == 0:
            return p % modulus == 1 and n % (p * p) != 0 and conductors(n // p, modulus)
    return n % modulus == 1


def disc(a, b):
    return a * b * b * lcm(a, b) ** 2


def pairs():
    A = [
        i
        for i in range(5, 578)
        if conductors(i, 4) or (i % 8 == 0 and conductors(i // 8, 4))
    ]
    B = [
        i
        for i in range(7, 121)
        if conductors(i, 3) or (i % 9 == 0 and conductors(i // 9, 3))
    ]
    for a in A:
        for b in B:
            d = gcd(2, a)
            m = (1 - up(Q(d, a)) - 2 * up(Q(1, b)) - 2 * up(Q(d, lcm(a, b)))) / 6
            if m <= 0 or disc(a, b) * m**5 * (1 - 5 * m) <= 1:
                yield a, b


@lru_cache(None)
def partial(a, b):
    """Bounds for the sums of the j smallest entries of q."""
    m = 1 if a % 2 else 2
    A, B, C = up(Q(m * m, a)), up(Q(1, b)), up(Q(m * m, lcm(a, b)))
    r = up(Q(3))
    a1 = A + 2 * B + 2 * C
    a2 = max(2 * (B + r * C), 2 * (A + B + C), 4 * B)
    a3 = max(3 * A, A + 4 * C, A + 2 * r * B + 2 * C)
    return tuple((j - x) / 6 for j, x in enumerate((a1, a2, a3, a2, a1, Q(0)), 1))


def max_index(a, b, bound):
    """If min q >= bound, return an upper bound on the signed index, or 0."""
    w = Q()
    P = Q(1)
    for x in partial(a, b):
        t = max(x, w + bound)
        P *= t - w
        w = t
    if w > 1:
        return 0
    if not P:
        return None
    return isqrt(int(1 / (disc(a, b) * P)))


def min_from_moment(m, l, r):
    """Infer a lower bound on t from l*t+r*sqrt(5*t) >= m."""
    if m <= 0:
        return Q()
    return (2 * m / (up(5 * r * r + 4 * l * m) + up(5 * r * r))) ** 2


def lower_odd(a, b):
    assert a % 2
    m = partial(a, b)[0]
    if b <= 19:
        assert b == 9 or pow(2, (b - 1) // 3, b) != 1
        if a % 8 == 5:
            u = (1 - up(Q(3, lcm(a, b))) - up(Q(1, b))) / 3
        else:
            u = (1 - up(Q(1, lcm(a, b))) - up(Q(1, a)) - up(Q(1, b))) / 3
        m = max(m, min_from_moment(u, 2, 1))
    return max(Q(0), m)


def phi(X, Y, Z):
    """Maximum of X*t+Y*t**2+Z*(1-t**2) on [0,1]."""
    return X + Y if X >= 2 * (Z - Y) else Z + X * X / (4 * (Z - Y))


def source(d, s, A, B, C):
    """Same-mode bound. Here s=Re(eta(2)) in odd conductor."""
    if d % 2:
        Y = up(B * B + C * C + 2 * s * B * C)
        Z = max(abs(C), up(B * B + C * C - 2 * s * B * C))
        return phi(Q(abs(A)), Y, Z) * up(Q(1, d))
    return phi(up(Q(2)) * abs(A), Q(), 2 * max(abs(B), abs(C))) * up(Q(1, d))


def uniform(a, b, A, B, C):
    """Lower bound before knowing the local order. Allow both cubic phases."""
    e = 1 if a % 8 == 1 else -1
    loss = max(
        source(a, e, A, B, C)
        + 2 * source(b, s, A, B, C)
        + 2 * source(lcm(a, b), e * s, A, B, C)
        for s in ((Q(-1, 2),) if b <= 19 else (Q(1), Q(-1, 2)))
    )
    return (A + B + C - loss) / 6


def sieve():
    fields = list(pairs())
    assert len(fields) == 41
    odd = {}
    even = []
    for a, b in fields:
        if a % 2:
            h = max_index(a, b, lower_odd(a, b))
            assert h is not None
            if h:
                odd[a, b] = h
        cuts = (
            (0, 1, 0),
            (0, 1, 1),
            (1, 1, 1),
            (2, 2, 1),
            (2, 1, 1),
            (1, 0, 0),
            (3, 2, 1),
        )
        lower = max(
            min_from_moment(uniform(a, b, A, B, C), A + B + C, C) for A, B, C in cuts
        )
        h = max_index(a, b, lower)
        if h is None or h >= (8 if a % 2 else 1):
            even.append((a, b))
    print("Conductor pairs", len(fields), "odd norm", odd, "even norm", even)
    assert odd == {(5, 7): 15, (5, 9): 2, (13, 13): 4}
    assert even == [(5, 7), (5, 9), (8, 7), (8, 9), (8, 13), (13, 13)]
    return odd, even


# A pair (a,b) denotes a+b*zeta, zeta=exp(pi*i/3).
roots = ((1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1))


def vector(*terms):
    return tuple(sum(c * roots[k % 6][i] for c, k in terms) for i in (0, 1))


def length(*terms):
    x, y = vector(*terms)
    return up(x * x + x * y + y * y)


def sharp(a, b, r, A, B, C, i=0, R=0):
    """Lower bound on A*x0+B*q0+C*y0, plus R*qi-xi if i>0."""
    m = -int(i > 0)

    def mode(j, d):
        if j == 2:
            loss = length((A, 2 * r), (m, i * j + 2 * r), (B, 0), (R, i * j), (C, j))
        else:
            X = length((A, 0), (m, j * i))
            bc = [(B, 0), (R, j * i)]
            if d % 2:
                Y = length(*bc, (C, j))
                Z = max(length(*bc, (-C, j)), abs(C))
                loss = phi(X, Y, Z)
            else:
                loss = phi(up(Q(2)) * X, Q(), 2 * max(length(*bc), abs(C)))
        return loss * up(Q(1, d))

    return (
        A + B + C + m + R - mode(3, a) - 2 * mode(2, b) - 2 * mode(1, lcm(a, b))
    ) / 6


def even_indices(even):
    n = {}
    for a, b in even:
        if a % 2:
            w = Q(1, 10**6)
        else:
            m = min(sharp(a, b, r, 1, 1, 1) for r in range(3))
            w = min_from_moment(m, 3, 1)
        n[a, b] = max_index(a, b, w)
    print("Bounded even-norm index limits", n)
    assert n == {
        (5, 7): 784,
        (5, 9): 139,
        (13, 13): 144,
        (8, 7): 51,
        (8, 9): 9,
        (8, 13): 1,
    }
    return n


def costs(s):
    return map(Q, s.split())


def high():
    delta = Q(1, 10**6)

    def test(a, b, r, line, i=0):
        A, B, C, R = costs(line)
        m = sharp(a, b, r, A, B, C, i, R)
        assert B >= 0 and C >= 0
        allowance = delta * (max(A, 0) + B + C) + C * up(5 * delta)
        assert m > allowance, (a, b, r, i, m - allowance)
        return R

    for a, b, r, A, B in [
        (5, 7, 2, "1.48", "1.38"),
        (5, 9, 0, ".96", ".54"),
        (5, 9, 1, "2.70", "3.23"),
        (5, 9, 2, "2.73", "2.52"),
        (13, 13, 1, "1.3875", "1.9875"),
        (13, 13, 2, "1.57", "1.49"),
    ]:
        test(a, b, r, A + " " + B + " 1 0")
    for a, b, r, lines in [
        (
            5,
            7,
            0,
            [
                "1.59 2.85 2.87 1.6",
                "3.85 .66 3.52 1.6",
                "-1 1.03 .05 1.1",
                "3.23 .27 2.42 1.2",
                "1.9 2.44 3.58 1.1",
            ],
        ),
        (
            5,
            7,
            1,
            [
                "1.8 4.8 1.36 3",
                "1 1.93 0 .7",
                "3.09 2.82 1.95 .9",
                "10.87 22.64 7.55 11.6",
                "1.71 3.53 1.45 .6",
            ],
        ),
        (
            13,
            13,
            0,
            [
                "7.8 7.87 12.45 1.4",
                "14.06 9.89 19.06 1.6",
                "-.94 1.09 .14 1.1",
                "6.93 3.71 8.59 1",
                "9.85 8.47 15.18 .8",
            ],
        ),
    ]:
        caps = [test(a, b, r, line, i) for i, line in enumerate(lines, 1)]
        if not r:
            assert 1 + sum(caps) < 8
        else:
            v = [min(caps), *caps]
            assert prod((v[i] + v[i + 3]) / 2 for i in range(3)) < 4
            assert sum(min(v[i], v[i + 3]) for i in range(3)) < 5
        print("Ratio caps", a, b, r, list(map(str, caps)))


def positive():
    err = Q(1, 10**6)

    def cost(j, d, i):
        return max(
            length((2 * u, 0), (u, i * j), (v, j))
            for u, v in ([(1, 1)] if j == 2 else [(1, 1), (Q(-1, 2), 1), (0, -1)])
        ) * up(Q(1, d))

    for i in range(1, 6):
        m = (4 - cost(3, 5, i) - 2 * cost(2, 7, i) - 2 * cost(1, 35, i)) / 6
        assert m - 3 * err - up(5 * err) > (Q(12, 100) if i == 3 else Q(1, 10))

    def cost3(j):
        return max(
            length((6 * u * w, 0), (6 * v * w, j), (u * t, -j))
            for u, v in ([(1, 1)] if j == 2 else [(1, 1), (Q(-1, 2), 1), (0, -1)])
            for w, t in [(1, 1), (Q(-1, 3), 1), (0, 1)]
        )

    assert [cost3(j) for j in (3, 2, 1)] == [Q(17, 2), 5, up(109)]
    m = (
        13
        - cost3(3) * up(Q(1, 5))
        - 2 * cost3(2) * up(Q(1, 7))
        - 2 * cost3(1) * up(Q(1, 35))
    ) / 6
    assert m - 12 * err - 6 * up(5 * err) > Q(3, 10)
    print("Full-degree large positive estimates verified.")


def indices():
    odd, even = sieve()
    upper = even_indices(even)
    high()
    positive()
    for a, b in even:
        p = b if b != 9 else 3

        def eligible(h, a=a, b=b, p=p):
            if h % 2 == 0 and (a % 2 == 0 or h % 16 != 8):
                return False
            if h % 2 and a % 2 and h > odd[a, b]:
                return False
            while h % p == 0:
                h //= p
            return any(i**3 == h for i in range(1, 11))

        yield a, b, [h for h in range(1, upper[a, b] + 1) if eligible(h)]


if __name__ == "__main__":
    print(list(indices()))
