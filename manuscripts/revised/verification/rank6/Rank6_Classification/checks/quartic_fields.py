"""Exact enumeration of quartic dimension rays at rank six.

See 'The finite calculation in degree four'. Arithmetic uses integers
throughout. Run quartic.py for the complete calculation. The field and
lattice routines are adapted from the author's rank-seven project.
"""

from functools import lru_cache
from itertools import product
from math import gcd, isqrt, prod


def square_root(n):
    if n >= 0:
        r = isqrt(n)
        if r * r == n:
            return r
    return None


def squarefree(n):
    return all(n % (i * i) for i in range(2, isqrt(n) + 1))


def quadratic_disc(n):
    return n if n % 4 == 1 else 4 * n


def admissible(ds):
    """Relative discriminant test when E<D. All real bounds scaled by M."""
    a, b, c = ds
    M = 10**6
    P = [isqrt(gcd(d, 2) * M * M // d) + 1 for d in ds]
    Q = [
        isqrt(gcd(d, 4) * (2 if b == c and j else 1) * M * M // d) + 1
        for j, d in enumerate(ds)
    ]
    # Upper bound on M q_0 by bisection.
    lo, hi = 0, M
    while hi - lo > 1:
        m = (lo + hi) // 2
        if m**3 * 3 * a * b * c >= 8 * M**3:
            hi = m
        else:
            lo = m
    u, v, _ = sorted(
        max(M // 600, (M // 2 - q) // 4, (M // 2 - q) // 2 - hi) for q in Q
    )
    w = max(M // 600, (M // 2 - min(Q)) // 4)
    J = P[1] + P[2]
    I = P[0] + (isqrt(2 * P[1] ** 2) + 1 if b == c else max(P[1:]))
    return a * (I * J) ** 2 >= 16 * b * c * (u * max(v, 2 * w - u)) ** 2


def positive(ds):
    """Two Fourier tests when E=D. Positive roots rounded outwards."""
    a, b, c = ds
    M = 10**6
    N = 3 * a * b * c
    P = [isqrt(M * M // d) + 1 for d in ds]
    R = [isqrt(M * M * (2 if b == c and j else 1) // d) + 1 for j, d in enumerate(ds)]
    D = isqrt(isqrt(N))
    for _ in range(5):
        low = [max((M // 2 - r) // 4, (M // 2 - r) // 2 - (M + D - 1) // D) for r in R]
        D = max(D, N * prod(low) // M**3)
    H = [
        2 * t
        if d % 2 == 0 or (d % 8 == 5 and (not j or b != c))
        else isqrt(5 * t * t) + 1
        if b == c and j and a % 8 == 5
        else 3 * t
        for j, (d, t) in enumerate(zip(ds, P))
    ]
    return D * M // 2 <= 4 * M + D * sum(P) and 5 * D * M <= 3 * (
        12 * M + D * (sum(H) + 4 * (isqrt(5 * M * M // D) + 1))
    )


@lru_cache(None)
def fields():
    out = set()
    ns = [n for n in range(1, 500) if squarefree(n)]
    for k in ns[1:]:
        a = quadratic_disc(k)
        if a >= 500:
            continue
        for n in ns[1:]:
            b = quadratic_disc(n)
            c = quadratic_disc(k * n // gcd(k, n) ** 2)
            if a < b < 500 and b < c:
                out.add((a, b, c))
        if any(k % p == 0 for p in range(3, k + 1, 4)):
            continue
        for n in ns:
            if gcd(n, k) != 1:
                continue
            if k % 2 == 0:
                b = 2 * a * n
            elif n % 2 and (k % 8 == 1) == (n % 4 == 1):
                b = a * n
            else:
                b = 4 * a * n
            if b < 500:
                out.add((a, b, b))
    return sorted(
        (ds for ds in out if admissible(ds) or positive(ds)),
        key=lambda ds: (prod(ds), ds),
    )


def cyclic_data(ds):
    d, c, _ = ds
    h, l = {5: (1, 2), 8: (2, 2), 13: (3, 2), 17: (4, 1)}[d]
    assert h * h + l * l == d
    if d == 8:
        r = c // 2
    else:
        r = (2 if d in (5, 13) else 1) * (c if c % 2 else c // 4)
    assert r % d == 0
    return r, r * h // d, r * l // d, h, l


# A field element is its coordinate vector multiplied by 16.
# raw(v,w) computes on numerators without any implicit scaling.
ONE = (16, 0, 0, 0)
ZERO = (0, 0, 0, 0)


def scale(v, n):
    return tuple(a * n for a in v)


def divide(v, n):
    assert n and all(a % n == 0 for a in v)
    return tuple(a // n for a in v)


def plus(v, w):
    return tuple(a + b for a, b in zip(v, w))


def minus(v, w):
    return tuple(a - b for a, b in zip(v, w))


def conjugate(v):
    a, b, x, y = v
    return a, b, -x, -y


def rotate(v):
    a, b, x, y = v
    return a, -b, -y, x


def reflect(v):
    a, b, x, y = v
    return a, -b, x, -y


class Field:
    def __init__(self, conductors):
        self.ds = conductors
        self.disc = prod(conductors)
        d, c, f = conductors
        self.cyclic = c == f
        self.d = d
        if not self.cyclic:
            h = square_root(self.disc)
            assert h and all(h % a == 0 for a in conductors)
            p, q, r = h // d, h // c, h // f
            self.automorphism = reflect
            self.axes = (1, 2, 3)
            self.diagonal = (1, d, c, f)

            def raw(v, w):
                a, b, x, y = v
                A, B, X, Y = w
                return (
                    a * A + d * b * B + c * x * X + f * y * Y,
                    a * B + b * A + p * (x * Y + y * X),
                    a * X + x * A + q * (b * Y + y * B),
                    a * Y + y * A + r * (b * X + x * B),
                )
        else:
            r, s, t, h, l = cyclic_data(conductors)
            self.automorphism = rotate
            self.axes = (1,)
            self.diagonal = (1, d, r, r)

            def raw(v, w):
                a, b, x, y = v
                A, B, X, Y = w
                j, k = b * X + x * B, b * Y + y * B
                return (
                    a * A + d * b * B + r * (x * X + y * Y),
                    a * B + b * A + s * (x * X - y * Y) + t * (x * Y + y * X),
                    a * X + x * A + h * j + l * k,
                    a * Y + y * A + l * j - h * k,
                )

        self.raw = raw

    def mul(self, v, w):
        return divide(self.raw(v, w), 16)

    def orbit(self, v):
        w = self.automorphism(v)
        return v, conjugate(v), w, conjugate(w)

    def elementary(self, v):
        a, b = v[:2]
        x, y, z, t = self.raw(v, conjugate(v))
        assert z == t == 0
        return (
            4 * a,
            2 * x + 4 * (a * a - self.d * b * b),
            4 * (a * x - self.d * b * y),
            x * x - self.d * y * y,
        )

    def integral(self, v):
        return all(a % 16**i == 0 for i, a in enumerate(self.elementary(v), 1))

    def primitive(self, v):
        """Unique positive primitive integral ray representative and norm."""
        assert v[0] > 0
        u = divide(v, gcd(*v))
        values = self.elementary(u)
        for d in (16, 8, 4, 2, 1):
            if all(x % d**i == 0 for i, x in enumerate(values, 1)):
                return scale(u, 16 // d), values[-1] // d**4
        raise AssertionError("No integral representative")

    def adjugate(self, v):
        w = self.automorphism(v)
        return self.mul(conjugate(v), self.mul(w, conjugate(w)))

    def floor_quadratic(self, v):
        a, b, x, y = v
        assert not (x or y)
        h = isqrt(self.d * b * b)
        return (a + (h if b >= 0 else -h - 1)) // 16

    def sign(self, v):
        def quadratic(w):
            if w == ZERO:
                return 0
            return 1 if self.floor_quadratic(w) >= 0 else -1

        a, b, x, y = v
        fixed = quadratic((a, b, 0, 0))
        # Multiply the anti-invariant part by the positive third radical.
        moving = quadratic(self.raw((0, 0, x, y), (0, 0, 1, 0)))
        if not fixed:
            return moving
        if moving == -fixed:
            return fixed * quadratic(self.raw(v, conjugate(v)))
        return fixed


def positive_pell(d, cap):
    """Nonidentity (x+y sqrt(d))/2 > 1 of norm one, trace x <= cap."""
    if d <= 13:
        u, v = {5: (3, 1), 8: (6, 2), 12: (4, 1), 13: (11, 3)}[d]
        x, y = u, v
        while x <= cap:
            yield x, y
            x, y = (x * u + d * y * v) // 2, (x * v + y * u) // 2
        return

    # Legendre's criterion applies both before and after halving.
    a = isqrt(d)
    m, n, b = 0, 1, a
    p, r, q, s = 0, 1, 1, 0
    while True:
        p, r = r, b * r + p
        q, s = s, b * s + q
        if r > cap:
            return
        h = r * r - d * s * s
        if h == 4:
            yield r, s
        if h == 1 and 2 * r <= cap:
            yield 2 * r, 2 * s
        m = n * b - m
        n = (d - m * m) // n
        b = (a + m) // n


@lru_cache(None)
def quadratic_rays(d, upper, inverse):
    """B=(u+v sqrt(d))/2 of norm m, B/B' in [1/inverse, upper].

    Each record also gives the trace of B/B'.  Trace cutoffs err upwards.
    """
    out = [(1, 2, 0, 2)]
    divisors = [m for m in range(1, d + 1) if d % m == 0 and squarefree(m)]
    for x, y in positive_pell(d, max(upper, inverse) + 1):
        assert x * x - d * y * y == 4
        (m,) = (m for m in divisors if (x + 2) % m == 0 and square_root((x + 2) // m))
        k = isqrt((x + 2) // m)
        assert y % k == 0
        u, v = m * k, y // k
        assert u * u - d * v * v == 4 * m
        if x <= upper + 1:
            out.append((m, u, v, x))
        if x <= inverse + 1:
            out.append((m, u, -v, x))
    return tuple(out)


# Four times a proposed generator of the positive relative units,
# indexed by faithful conductor. Certified in relative_generator.
WITNESS = {
    15: (11, 3, 2, 1),
    16: (28, 8, 12, 4),
    17: (13, 1, 3, -1),
    20: (16, 4, 4, 4),
    35: (31, 7, 4, 1),
    39: (9, 1, 1, 0),
    40: (76, 32, 20, 12),
    48: (92, 24, 20, 12),
    52: (48, 12, 12, 4),
    55: (11, 1, 1, 0),
    80: (796, 280, 164, 68),
    95: (61, 19, 5, 2),
    112: (28, 4, 4, 0),
    115: (571, 253, 45, 28),
    120: (236, 96, 36, 20),
    155: (31, 11, 2, 1),
    176: (1756, 616, 244, 100),
    208: (10396, 3224, 1284, 436),
    240: (476, 120, 52, 12),
    272: (412, 136, 44, 20),
}


def primes(bound):
    return [
        p for p in range(2, bound + 1) if all(p % i for i in range(2, isqrt(p) + 1))
    ]


AUXILIARY = primes(1009)


def test_odd_index(K, u, p):
    # Test the lines u*(sigma u)^k and (sigma u) modulo auxiliary primes.
    remaining = set(range(p))
    for ell in AUXILIARY:
        if ell == 2 or K.disc % ell == 0 or (ell**4 - 1) % p:
            continue

        def mm(v, w, ell=ell):
            return tuple(z % ell for z in K.raw(v, w))

        x = tuple(z * pow(16, -1, ell) % ell for z in u)
        identity = (1, 0, 0, 0)
        w = identity
        e = (ell**4 - 1) // p
        while e:
            if e % 2:
                w = mm(w, x)
            e //= 2
            x = mm(x, x)
        if w == identity:
            continue
        # sigma(w) is also nonidentity, excluding the last line.
        t = rotate(w)
        for k in range(p):
            if w != identity:
                remaining.discard(k)
            w = mm(w, t)
        if not remaining:
            return
    raise AssertionError((K.ds, p, remaining))


@lru_cache(None)
def relative_generator(ds):
    K = Field(ds)
    d, c, _ = ds
    wit = WITNESS[c]
    u = scale(wit, 4)
    assert K.integral(u) and K.mul(u, conjugate(u)) == ONE
    assert K.sign(minus(u, ONE)) > 0 and all(K.sign(z) > 0 for z in K.orbit(u))
    x, y, _, _ = wit
    assert y > 0 and x * x * d**3 < c**6
    # A nontrivial binary kernel would contain (1,1).
    w = K.mul(u, rotate(u))
    a, b, z, t = divide(plus(plus(w, conjugate(w)), scale(ONE, 2)), 8)
    assert z == t == 0 and (a * a - d * b * b) % 4 == 0
    n = square_root((a * a - d * b * b) // 4)
    assert n is None or square_root(a + 2 * n) is None
    for p in primes(36)[1:]:
        test_odd_index(K, u, p)
    return u


def pell_bounds(x, v, step):
    # Outward integer bounds on step * B/B', using x = r + 1/r.
    if v >= 0:
        return step * x // 2, step * x
    return step // x, (2 * step + x - 1) // x


def biquadratic_rays(K, P, T):
    tables = []
    for i, d in enumerate(K.ds, 1):
        table = {}
        for m, u, v, x in quadratic_rays(d, P * T, T):
            b = [u, 0, 0, 0]
            b[i] = v
            table.setdefault(m, []).append((*pell_bounds(x, v, T), tuple(b)))
        tables.append(table)
    for m in sorted(set(tables[0]) & set(tables[1]) & set(tables[2])):
        for (i, I, a), (j, J, b) in product(tables[0][m], tables[1][m]):
            if max(i, j) > T * T * min(I, J):
                continue
            for k, H, c in tables[2][m]:
                if max(i, j, k) > T * T * min(I, J, H):
                    continue
                # a,b,c represent twice the quadratic B's; y represents 8mY.
                y = K.raw(a, K.raw(b, c))
                z = plus(y, scale(plus(a, plus(b, c)), 4 * m))
                if K.raw(z, z) == scale(y, 4 * z[0]):
                    yield K.primitive(z)


def cyclic_rays(K, P, T):
    u = relative_generator(K.ds)
    lower = K.floor_quadratic(plus(u, conjugate(u))) - 1
    assert lower >= 2
    bound = 0
    powers = {0: ONE}
    while lower ** (bound + 1) <= P * T:
        bound += 1
        powers[bound] = K.mul(powers[bound - 1], u)
        powers[-bound] = conjugate(powers[bound])

    def dyadic(x):
        # Binary log up to one, without floating point.
        b = K.floor_quadratic(plus(x, conjugate(x))).bit_length() - 1
        return b if K.sign(minus(x, ONE)) >= 0 else -b

    logs = {x: (dyadic(x), dyadic(rotate(x))) for x in powers.values()}
    table = [
        (*pell_bounds(x, v, T), (u0, v, 0, 0))
        for _, u0, v, x in quadratic_rays(K.d, P * T, T)
    ]
    for a, h in product(powers.values(), repeat=2):
        i, j = logs[a]
        k, l = logs[h]
        if abs(j - k) > 2 + T.bit_length() or not -2 <= i + l <= P.bit_length() + 2:
            continue
        r = K.mul(a, rotate(h))
        if K.sign(minus(r, ONE)) < 0:
            continue
        t = plus(r, conjugate(r))
        i = K.floor_quadratic(t)
        j = K.floor_quadratic(rotate(t))
        if i > P + 1 or j > T + 1:
            continue
        for lo, hi, b in table:
            if lo * (j - 1) > T**3 * (i + 1) or T * (i - 1) > hi * (j + 1) * T * T:
                continue
            x, y, _, _ = K.raw(b, plus(t, scale(ONE, 2)))
            root = square_root(x * x - K.d * y * y)
            if root is not None:
                z = K.raw(K.raw(b, plus(ONE, r)), (x + root, -y, 0, 0))
                yield K.primitive(z)


def rays(K, P, T):
    """Primitive integral representatives with W_0 <= P and W_i <= T off 0."""
    assert 1 <= T <= P
    enum = cyclic_rays if K.cyclic else biquadratic_rays
    yield from enum(K, P, T)
