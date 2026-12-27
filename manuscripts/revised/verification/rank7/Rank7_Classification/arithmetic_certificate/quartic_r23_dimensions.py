"""From quartic rays to ordinary and signed formal codegrees.

All filters are necessary conditions. In a complement consisting of three
rational codegrees the characters need not be rational. Their fields are
resolved after this calculation, before reconstructing the trace lattice.
"""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import gcd, lcm
from typing import NamedTuple

from quartic_r23_fields import (
    Field, ONE, fields, minus, scale, divide, rays, quadratic_rays, square_root,
)

HEIGHT = 10**93
RATIONAL_MIN = Q(2,5)
MIXED_MIN = Q(3,8)


class Pair(NamedTuple):
    singleton: int
    disc: int
    trace: int
    norm: int
    ratio_trace: int


class Dimension:
    def __init__(self, K, w, n):
        self.K, self.w, self.n = K, w, n
        self.adj = K.adjugate(w)
        assert K.mul(self.adj, w) == scale(ONE, n)
        self.s = Q(self.adj[0], 4*n)
        self.units = galois_units(K, w, self.adj, n)
        self.squares = tuple(Q(b, 32*n*n) for b in fourier_num(K, self.adj))

    def trace(self, z):
        return Q(self.K.mul(z, self.adj)[0], 4*self.n)

    def energy(self, complement):
        values = list(self.squares)
        if isinstance(complement, Pair):
            _, d, L, M, x = complement
            values[self.K.ds.index(d)] += 2*Q(L, M)**2*Q(x-2, x+2)
        return values

    def norm_lower(self):
        return tuple(self.trace(self.K.mul(u, u))+1-self.s for u in self.units)

    def norms(self, complement):
        values = list(self.norm_lower())
        if isinstance(complement, Pair):
            _, d, L, M, x = complement
            j = self.K.ds.index(d)+1
            for i in range(1, 4):
                if i != j:
                    values[i] += (x-2)*Q(L, M)
        return values


def galois_units(K, w, adj, n):
    return tuple(divide(K.mul(w, g), n) for g in K.orbit(adj))


def fourier_num(K, adj):
    # Squared nonconstant Fourier coefficients of 1/w times 32*n^2.
    _, b, x, y = adj
    _, d, e, f = K.diagonal
    if K.cyclic:
        return 2*d*b*b, e*(x*x+y*y), e*(x*x+y*y)
    return 2*d*b*b, 2*e*x*x, 2*f*y*y


def scale_gcd(K, adj, n, units, j):
    """A possible scale divides the returned integer. Zero rejects a ray."""
    # Both differences have zero complementary coordinates.
    a = K.orbit(adj)
    opposite = [k for k in (1, 2, 3) if k != j]
    monomials = [minus(a[j], a[0]), minus(a[opposite[0]], a[opposite[1]])]
    value = 0
    for i in [j] + opposite:
        more = list(monomials)
        for _ in range(3):
            more = [K.mul(z, units[i]) for z in more]
            monomials.extend(more)
            for z in more:
                value = gcd(value, z[0])
                if value and (value % (4*n) or value <= adj[0]):
                    return 0
    assert value > 0
    return value//(4*n)


def ordinary_scales(K, w, n):
    if n > HEIGHT:
        return
    adj = K.adjugate(w)
    # First test the Fourier limits even at the lowest possible mass.
    b = fourier_num(K, adj)
    low, den = (3,8)
    if den*adj[0] < 4*low*n:
        return
    if any(d*v*low**2 > 2*gcd(d, 2)*(den*adj[0])**2
           for d, v in zip(K.ds, b)):
        return
    orbit = K.orbit(w)[1:]
    if any(K.sign(minus(w, g)) <= 0 for g in orbit):
        return
    if not K.cyclic and any(K.raw(w, g)[i] == 0 for i, g in enumerate(orbit, 1)):
        return
    units = galois_units(K, w, adj, n)
    admissible = {}
    for j in K.axes:
        c = scale_gcd(K, adj, n, units, j)
        if not c:
            continue
        # h divides c and 3/8 <= adj[0]/(4*n*h) < 1.
        lo = adj[0]//(4*n)+1
        hi = 2*adj[0]//(3*n)
        if hi < lo:
            continue
        if hi <= c//lo:
            scales = (h for h in range(lo, hi+1) if c % h == 0)
        else:
            scales = (c//k for k in range((c+hi-1)//hi, c//lo+1) if c % k == 0)
        for h in scales:
            m = n*h**4
            if not 4*K.disc <= m <= HEIGHT or m % K.disc:
                continue
            s = Q(adj[0], 4*n*h)
            if any(d*v > 32*gcd(d, 2)*(n*h)**2 for d, v in zip(K.ds, b)):
                continue
            admissible.setdefault(h, []).append(j)
    for h, js in admissible.items():
        D = Dimension(K, scale(w, h), n*h**4)
        assert MIXED_MIN <= D.s < 1
        if D.s >= RATIONAL_MIN and tuple(js) == K.axes:
            js.append(0)
        yield D, js


@lru_cache(None)
def primes_of(n):
    # Division to exhaustion. Here the prime supports are small.
    p = 2
    out = []
    while p*p <= n:
        if n % p == 0:
            out.append(p)
            while n % p == 0:
                n //= p
        p += 1 if p == 2 else 2
    if n > 1:
        out.append(n)
    return tuple(out)


def supported(x, n):
    while x > 1:
        g = gcd(x, n)
        if g == 1:
            return False
        x //= g
    return x == 1


def divisors(n, support, a, b):
    """List d | n with d = -b mod a and full valuations off support."""
    assert gcd(a, b) == 1
    groups = []
    for p in support:
        powers = [1]
        while n % p == 0:
            n //= p
            powers.append(powers[-1]*p)
        if a % p and len(powers) > 1:
            groups.append(powers)
    if gcd(a, n) != 1:
        return
    left, right = [n], [1]
    for powers in sorted(groups, key=len, reverse=True):
        left = [x*y for x in left for y in powers]
        if len(left) > len(right):
            left, right = right, left
    # Invert only on the shorter list. This also works for a=1.
    targets = {}
    for x in left:
        targets.setdefault(-b * pow(x, -1, a) % a, []).append(x)
    for y in right:
        for x in targets.get(y % a, ()):
            yield x*y



def rational(D):
    v = 1-D.s
    primes = primes_of(D.n)
    for g in range(4, int(3/v)+1):
        if not supported(g, D.n) or v <= Q(1, g):
            continue
        a, b = (v-Q(1, g)).as_integer_ratio()
        assert supported(b, D.n)
        for i in divisors(b*b, primes, a, b):
            if i > b:
                continue
            h = (i+b)//a
            if h < g or not supported(h, D.n):
                continue
            k = Q(b*h, a*h-b)
            if k.denominator == 1 and supported(k.numerator, D.n):
                if (g,h,k.numerator)!=(4,4,16):
                    yield g, h, k.numerator


def mixed(D, j, cap, signed=False):
    K = D.K
    d = K.ds[j-1]
    n = D.n
    a, b = (1-D.s).as_integer_ratio()
    assert supported(b, n)
    primes = primes_of(n)
    limit = Q(gcd(d, 4 if signed else 2), d)
    for m, u, v, x in quadratic_rays(d, cap, 1):
        if v <= 0 or n % m:
            continue
        candidates = ((r+b)//a for r in divisors(u*b*b, primes, a, b))
        for g in candidates:
            if g < 4 or g > cap or not supported(g, n):
                continue
            # 1-s = 1/g + u/(k*m) with F=k*(u+v sqrt(d))/2.
            if a*g <= b:
                continue
            k, rem = divmod(u*b*g, m*(a*g-b))
            if rem or k < 1 or not supported(k, n):
                continue
            L, M = k*u, k*k*m
            if L < 2*d or L > 2*cap or L % d:
                continue
            index2, rem = divmod(n*g*M, K.disc*d)
            if rem or square_root(index2) is None:
                continue
            if not signed and g<10 and 2*L==M:
                continue
            pair = Pair(g, d, L, M, x)
            if D.energy(pair)[j-1] <= limit:
                yield pair


def moment_test(D, complement):
    """The monomials in the common induction objects contain the unit."""
    if isinstance(complement, Pair):
        g, d, L, M, x = complement
        j = D.K.ds.index(d)+1
        weights = [Q(L, M)]*2
        for _ in range(5):
            weights.append(x*weights[-1]-weights[-2])
    else:
        j = 0
    for exps in product(range(4), repeat=3):
        u = ONE
        for k, e in enumerate(exps, 1):
            for _ in range(e):
                u = D.K.mul(u, D.units[k])
        t = D.trace(u)
        if j:
            t += Q(1, g) + weights[sum(exps)-exps[j-1]]
        else:
            t += 1-D.s
        if t.denominator != 1 or t < 1:
            return False
    return True


def ordinary_spectra(counts):
    for ds in fields():
        K = Field(ds)
        large = 10**6 if min(ds)<=12 else 500
        kind = "cyclic" if K.cyclic else "biquadratic"
        for w, n in rays(K, HEIGHT, 500, large, cheap=True):
            counts[kind, "rays"] += 1
            for D, js in ordinary_scales(K, w, n):
                counts[kind, "dimensions"] += 1
                for j in js:
                    rows = mixed(D, j, D.w[0]//4) if j else rational(D)
                    for fs in rows:
                        if not moment_test(D, fs):
                            continue
                        counts[kind, "mixed" if j else "rational"] += 1
                        yield D, fs


def signed_dimensions(D):
    # E need not generate K. Include the identity relative units.
    K = D.K
    cap = D.w[0]//4
    for w, n in rays(K, cap, cap, cap):
        if not supported(n, D.n) or any(K.sign(minus(w, v)) < 0
                                       for v in K.orbit(w)[1:]):
            continue
        adj = K.adjugate(w)
        least = adj[0]//(4*n) + 1
        greatest = min(adj[0]//n, 16*cap//w[0])
        for h in range(least, greatest+1):
            m = n*h**4
            if m % D.n or not supported(h, D.n):
                continue
            e = scale(w, h)
            if K.sign(minus(D.w, e)) <= 0:
                continue
            num = K.mul(e, D.adj)
            if any(z % D.n for z in num):
                continue
            alpha = divide(num, D.n)
            if not K.integral(alpha):
                continue
            if any(K.sign(minus(g, alpha)) <= 0 for g in K.orbit(alpha)[1:]):
                continue
            yield Dimension(K, e, m), alpha


def signed_spectra(D, ordinary, counts):
    K = D.K
    O = D.energy(ordinary)
    norms = D.norms(ordinary)

    def projects(T):
        return all(c*v <= gcd(c, 4) and c*(2*u+v) <= 4
                   for c, u, v in zip(K.ds, O, T))

    for E, alpha in signed_dimensions(D):
        counts[K.ds, "signed dimensions"] += 1
        if not projects(E.squares):
            continue
        lower = E.norm_lower()
        if any(a < b for a, b in zip(norms, lower)):
            continue
        copies = K.orbit(alpha)

        def fixed(j):
            return ((norms[j]-lower[j]) % 4 == 0
                    and (E.trace(copies[j])-D.s).denominator == 1)

        if E.s >= D.s and all(fixed(j) for j in (1, 2, 3)):
            raise AssertionError("Signed rational-codegree case needs checking")
        for j in K.axes:
            if not fixed(j):
                continue
            counts[K.ds, "signed mixed axes"] += 1
            for fs in mixed(E, j, D.w[0]//4, signed=True):
                if not projects(E.energy(fs)):
                    continue
                if any(a < b or (a-b) % 4 for a, b in zip(norms, E.norms(fs))):
                    continue
                if not moment_test(E, fs):
                    continue
                counts[K.ds, "signed mixed spectra"] += 1
                yield E, fs
