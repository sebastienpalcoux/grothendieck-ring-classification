"""Exact arithmetic for the positive quadratic chapter."""

from fractions import Fraction as F
from functools import cache
from math import isqrt


def isq(n):
    return n >= 0 and isqrt(n) ** 2 == n


def lowroot(x):
    """Round the nonnegative square root down to a multiple of 10^-12."""
    scale = 10**12
    return F(isqrt(x.numerator * scale**2 // x.denominator), scale)


def uroot(x):
    return lowroot(x) + F(1, 10**12)


def factors(n):
    p = 2
    while p * p <= n:
        if n % p == 0:
            e = 0
            while n % p == 0:
                n //= p
                e += 1
            yield p, e
        p += 1
    if n > 1:
        yield n, 1


@cache
def divisors(n):
    a = [1]
    for p, e in factors(n):
        a = [d * p**j for d in a for j in range(e + 1)]
    return sorted(a)


@cache
def fundamental(c):
    d = c // 4 if c % 4 == 0 else c
    return (
        d != 1
        and (c % 4 == 1 or c % 4 == 0 and d % 4 in (2, 3))
        and all(e == 1 for p, e in factors(abs(d)))
    )


@cache
def pell(c):
    """Trace of the least totally positive unit."""
    d = c if c % 4 else c // 4
    a0 = isqrt(d)
    x, y = 0, 1
    p, q, r, t = 1, 0, 0, 1
    while True:
        a = (a0 + x) // y
        p, q, r, t = a * p + q, p, a * r + t, r
        if p * p - d * r * r == 1:
            break
        x = a * y - x
        y = (d - x * x) // y
    T = 2 * p
    if c % 8 == 5:
        lo, hi = 1, T
        while hi - lo > 1:
            i = (lo + hi) // 2
            if i**3 - 3 * i < T:
                lo = i
            else:
                hi = i
        if hi**3 - 3 * hi == T and (hi * hi - 4) % c == 0 and isq((hi * hi - 4) // c):
            T = hi
    assert (T * T - 4) % c == 0 and isq((T * T - 4) // c)
    return T


@cache
def trace(c, n):
    t = pell(c)
    a, b = 2, t
    for _ in range(n):
        a, b = b, t * b - a
    return a


@cache
def B1(c):
    return next(
        q
        for q in divisors(c)
        if (pell(c) + 2) % q == 0
        and isq((pell(c) + 2) // q)
        and all(e == 1 for p, e in factors(q))
    )


def qlower(s, S, L):
    # s <= mass <= S, L a lower bound on the constant coefficient cost
    return max(
        -3 + 4 * s + 2 * (1 - S) ** 2 / (1 - L),
        3 * L - 1 - S,
        F(1, 3) - 2 * S,
        2 * s - 1,
    )


@cache
def conductor_bound(c):
    return uroot(F(1, c))


def qupper(s, c, x):
    # x an upper bound on 1/D
    b, d = conductor_bound(c), s - 2 * x
    g = min(b, 3 * b - 4 * d) if c % 8 == 5 else b if c % 2 else 2 * b - 2 * d
    return g + 2 * uroot(6 * x)
