"""Quartic field arithmetic for the rank-eight proofs.

Adapted from the arithmetic certificate of the rank-seven manuscript,
quartic_r23_fields.py, quartic_r23_dimensions.py and quartic_r23_descent.py.
The algorithms follow sections 10.5 and 10.6 there. Additional cyclic
witnesses are verified with the enlarged index test in this paper.
All coordinates have denominator 16.
"""
from fractions import Fraction as Q
from math import lcm
from functools import lru_cache
from itertools import product
from math import gcd, isqrt, prod


def square_root(n):
    if n >= 0:
        r = isqrt(n)
        if r*r == n:
            return r
    return None


def squarefree(n):
    return all(n % (i*i) for i in range(2, isqrt(n) + 1))


def quadratic_disc(n):
    return n if n % 4 == 1 else 4*n


def cyclic_data(ds,alternate=False):
    d,c,_=ds
    if (d,c)==(40,80):
        return (10,1,3,1,3) if alternate else (10,3,1,3,1)
    if (d,c)==(17,136):
        return 34,8,2,4,1
    h,l={5:(1,2),8:(2,2),13:(3,2),17:(4,1),41:(4,5),
         29:(5,2),37:(1,6),65:((8,1) if alternate else (4,7)),
         73:(8,3),89:(8,5),97:(4,9)}[d]
    assert h*h+l*l==d
    if d%2==0:
        r=c//2
    else:
        r=(2 if d%8==5 else 1)*(c if c%2 else c//4)
    assert r%d==0
    return r,r*h//d,r*l//d,h,l


ONE = (16, 0, 0, 0)
ZERO = (0, 0, 0, 0)


def scale(v, n):
    return tuple(a*n for a in v)


def divide(v, n):
    assert n and all(a % n == 0 for a in v)
    return tuple(a//n for a in v)


def plus(v, w):
    return tuple(a+b for a, b in zip(v, w))


def minus(v, w):
    return tuple(a-b for a, b in zip(v, w))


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
    def __init__(self, conductors, alternate=False):
        self.ds = conductors
        self.alternate = alternate
        self.disc = prod(conductors)
        d, c, f = conductors
        self.cyclic = c == f
        self.d = d
        if not self.cyclic:
            h = square_root(self.disc)
            assert h and all(h % a == 0 for a in conductors)
            p, q, r = h//d, h//c, h//f
            self.automorphism = reflect
            self.axes = (1, 2, 3)
            self.diagonal = (1, d, c, f)

            def raw(v, w):
                a, b, x, y = v
                A, B, X, Y = w
                return (a*A + d*b*B + c*x*X + f*y*Y,
                        a*B + b*A + p*(x*Y+y*X),
                        a*X + x*A + q*(b*Y+y*B),
                        a*Y + y*A + r*(b*X+x*B))
        else:
            r,s,t,h,l = cyclic_data(conductors,alternate)
            if d==40:
                self.d = d = 10
            self.automorphism = rotate
            self.axes = (1,)
            self.diagonal = (1, d, r, r)

            def raw(v, w):
                a, b, x, y = v
                A, B, X, Y = w
                j, k = b*X + x*B, b*Y + y*B
                return (a*A + d*b*B + r*(x*X+y*Y),
                        a*B + b*A + s*(x*X-y*Y) + t*(x*Y+y*X),
                        a*X + x*A + h*j + l*k,
                        a*Y + y*A + l*j - h*k)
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
        return (4*a, 2*x+4*(a*a-self.d*b*b),
                4*(a*x-self.d*b*y), x*x-self.d*y*y)

    def integral(self, v):
        return all(a % 16**i == 0
                   for i, a in enumerate(self.elementary(v), 1))

    def primitive(self, v):
        """Unique positive primitive integral ray representative and norm."""
        assert v[0] > 0
        u = divide(v, gcd(*v))
        values = self.elementary(u)
        for d in (16, 8, 4, 2, 1):
            if all(x % d**i == 0 for i, x in enumerate(values, 1)):
                return scale(u, 16//d), values[-1]//d**4
        raise AssertionError("No integral representative")

    def adjugate(self, v):
        w = self.automorphism(v)
        return self.mul(conjugate(v), self.mul(w, conjugate(w)))

    def floor_quadratic(self, v):
        a, b, x, y = v
        assert not (x or y)
        h = isqrt(self.d*b*b)
        return (a + (h if b >= 0 else -h-1))//16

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
        u, v = {5: (3, 1), 8: (6, 2), 10: (38,12), 12: (4, 1), 13: (11, 3)}[d]
        x, y = u, v
        while x <= cap:
            yield x, y
            x, y = (x*u + d*y*v)//2, (x*v + y*u)//2
        return

    # Legendre's criterion applies both before and after halving.
    a = isqrt(d)
    m, n, b = 0, 1, a
    p, r, q, s = 0, 1, 1, 0
    while True:
        p, r = r, b*r+p
        q, s = s, b*s+q
        if r > cap:
            return
        h = r*r - d*s*s
        if h == 4:
            yield r, s
        if h == 1 and 2*r <= cap:
            yield 2*r, 2*s
        m = n*b - m
        n = (d-m*m)//n
        b = (a+m)//n


@lru_cache(None)
def quadratic_rays(d, upper, inverse):
    """B=(u+v sqrt(d))/2 of norm m, B/B' in [1/inverse, upper].

    Each record also gives the trace of B/B'.  Trace cutoffs err upwards.
    """
    out = [(1, 2, 0, 2)]
    divisors = [m for m in range(1, d+1) if d % m == 0 and squarefree(m)]
    for x, y in positive_pell(d, max(upper, inverse)+1):
        assert x*x-d*y*y == 4
        m, = (m for m in divisors
              if (x+2) % m == 0 and square_root((x+2)//m))
        k = isqrt((x+2)//m)
        assert y % k == 0
        u, v = m*k, y//k
        assert u*u-d*v*v == 4*m
        if x <= upper+1:
            out.append((m, u, v, x))
        if x <= inverse+1:
            out.append((m, u, -v, x))
    return tuple(out)


# Witnesses for four times a relative unit in the cyclic radical basis.
# These are certified below, including primitivity in the positive lattice.
WITNESS = {
    15: (11, 3, 2, 1),
    20: (16, 4, 4, 4),
    35: (31, 7, 4, 1),
    40: (76, 32, 20, 12),
    55: (11, 1, 1, 0),
    95: (61, 19, 5, 2),
    115: (571, 253, 45, 28),
    120: (236, 96, 36, 20),
    155: (31, 11, 2, 1),
    195: (971, 429, 59, 36),
    215: (29236, 13072, 1696, 1048),
    235: (1171, 235, 36, 47),
    255: (1271, 561, 67, 42),
    260: (3376, 1508, 356, 220),
    280: (556, 224, 52, 36),
    295: (181, 59, 7, 6),
    335: (4351, 1943, 202, 125),
    340: (3056, 612, 156, 204),
    355: (71, 29, 3, 2),
    395: (9721, 4345, 416, 257),
    415: (818791, 366113, 34189, 21126),
    420: (2096, 924, 172, 108),
    435: (29, 3, 1, 0),
    440: (796, 352, 64, 40),
    455: (451, 91, 10, 13),
    515: (12871, 5665, 481, 292),
    520: (9356, 3744, 684, 372),
    535: (54031, 14873, 1369, 1374),
    555: (7211, 3219, 260, 161),
    580: (2896, 1276, 204, 124),
    595: (38671, 17255, 1348, 831),
    615: (7991, 3567, 274, 169),
    16: (28, 8, 12, 4),
    48: (92, 24, 20, 12),
    80: (796, 280, 164, 68),
    112: (28, 4, 4, 0),
    176: (1756, 616, 244, 100),
    208: (10396, 3224, 1284, 436),
    240: (476, 120, 52, 12),
    272: (412, 136, 44, 20),
    304: (241372, 84056, 25308, 10708),
    336: (956, 336, 96, 40),
    368: (92, 28, 8, 4),
    464: (26908, 9512, 2308, 956),
    496: (20092, 6944, 1656, 664),
    528: (841628, 297528, 67676, 28028),
    560: (3196, 1120, 248, 104),
    592: (29596, 9176, 2052, 1012),
    624: (6236, 2184, 460, 188),
}


EXTRA={
    (17,136):(268,64,64,8),
    (40,80):(796,144,264,120),
    (17,85):(25156,6080,3824,464),
    (17,17):(13,1,3,-1),
    (13,39):(9,1,1,0),
    (13,52):(48,12,12,4),
    (41,41):(37,5,7,3),
    (13,104):(3532,864,612,228),
}


MORE = {
    (5, 660): (44, 12, 2, 2),
    (5, 680): (23116, 10336, 1508, 932),
    (5, 740): (33296, 14652, 2076, 1260),
    (5, 760): (76, 8, 4, 0),
    (5, 820): (496, 164, 28, 12),
    (5, 840): (28556, 12768, 1676, 1036),
    (5, 635): (1539871, 663575, 51620, 30595),
    (5, 655): (2096, 820, 68, 36),
    (5, 695): (67141, 29051, 2153, 1282),
    (5, 715): (1621, 715, 51, 32),
    (5, 755): (1661, 711, 51, 30),
    (5, 795): (353771, 158205, 10673, 6596),
    (5, 815): (63776191, 28521577, 1900339, 1174474),
    (5, 835): (1660811, 692883, 46236, 30843),
    (5, 895): (22021, 9845, 626, 387),
    (13, 260): (103216, 28620, 12252, 3708),
    (13, 91): (87, 21, 8, 3),
    (13, 143): (5287, 891, 315, 186),
    (13, 195): (61, 15, 4, 1),
    (13, 247): (243, 57, 14, 3),
    (17, 204): (38, 6, 6, 2),
    (17, 408): (64, 12, 8, 0),
    (17, 476): (472, 112, 60, 8),
    (17, 221): (13732, 3328, 1296, 160),
    (17, 357): (1270916, 279552, 90560, 6688),
    (17, 493): (5595037078852, 1356995797312, 353694516464, 43541782384),
    (17, 561): (557, 33, 19, 15),
    (17, 629): (1474372, 357568, 82512, 10160),
    (29, 116): (112, 20, 20, 4),
    (29, 87): (1475, 273, 155, 30),
    (37, 111): (181, 27, 13, 10),
    (41, 205): (21316, 1600, 1168, 1168),
    (65, 65): (61, 7, 9, 5),
    (73, 73): (37956, 4416, 6160, 1136),
    (89, 89): (80452, 5440, 10096, 624),
    (97, 97): (93, 9, 11, 7),
}


def primes(bound):
    return [p for p in range(2, bound+1)
            if all(p % i for i in range(2, isqrt(p)+1))]


AUXILIARY = primes(6000)


def test_odd_index(K, u, p):
    # Test the lines u*(sigma u)^k and (sigma u) modulo auxiliary primes.
    remaining = set(range(p))
    for ell in AUXILIARY:
        if ell == 2 or K.disc % ell == 0 or (ell**4-1) % p:
            continue

        def mm(v, w):
            return tuple(z % ell for z in K.raw(v, w))

        x = tuple(z*pow(16, -1, ell) % ell for z in u)
        identity = (1, 0, 0, 0)
        w = identity
        e = (ell**4 - 1)//p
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
def relative_generator(ds,alternate=False):
    K = Field(ds,alternate)
    d, c, _ = ds
    if (d,c) in MORE:
        wit = MORE[d,c]
    else:
        wit = WITNESS[c] if d in (5,8) else EXTRA[d,c]
    if alternate:
        wit = {(40,80):(156,48,56,40),(65,65):(4676,576,816,48)}[d,c]
    u = scale(wit, 4)
    assert K.integral(u) and K.mul(u, conjugate(u)) == ONE
    assert K.sign(minus(u, ONE)) > 0 and all(K.sign(z) > 0 for z in K.orbit(u))
    x, y, _, _ = wit
    exp=next(k for k in (4,6,8) if x*d**(k//2)<c**k)
    assert y > 0 and x*d**(exp//2) < c**exp
    # A nontrivial binary kernel would contain (1,1).
    w = K.mul(u, rotate(u))
    a, b, z, t = divide(plus(plus(w, conjugate(w)), scale(ONE, 2)), 8)
    assert z == t == 0 and (a*a - K.d*b*b) % 4 == 0
    n = square_root((a*a - K.d*b*b)//4)
    assert n is None or square_root(a+2*n) is None
    for p in primes(4*exp**2-1)[1:]:
        test_odd_index(K, u, p)
    return u


def pell_bounds(x, v, step):
    # Outward integer bounds on step * B/B', using x = r + 1/r.
    if v >= 0:
        return step*x//2, step*x
    return step//x, (2*step+x-1)//x


def biquadratic_rays(K, leading, small, large, cheap):
    short = min(large, 20) if cheap and K.ds[1]>=13 else large
    tabs = []
    for i, d in enumerate(K.ds, 1):
        tab = {}
        for m, u, v, x in quadratic_rays(d, leading*large, large):
            b = [u, 0, 0, 0]
            b[i] = v
            tab.setdefault(m, []).append((*pell_bounds(x, v, large), tuple(b)))
        tabs.append(tab)

    for m in sorted(set(tabs[0]) & set(tabs[1]) & set(tabs[2])):
        for (i, I, a), (j, J, b) in product(tabs[0][m], tabs[1][m]):
            if max(i, j) > large**2*min(I, J):
                continue
            for k, H, c in tabs[2][m]:
                if max(k,j) > short**2 * min(J,H):
                    continue
                least_upper = min(I, J, H)
                if max(i, j, k) > large**2*least_upper:
                    continue
                if sorted((i, j, k))[1] > small**2*least_upper:
                    continue
                # a,b,c represent twice the B's, y represents 8mY.
                y = K.raw(a, K.raw(b, c))
                z = plus(y, scale(plus(a, plus(b, c)), 4*m))
                if K.raw(z, z) == scale(y, 4*z[0]):
                    yield K.primitive(z)


def cyclic_rays(K, leading, small, large, cheap):
    u = relative_generator(K.ds,K.alternate)
    lower = K.floor_quadratic(plus(u, conjugate(u)))-1
    assert lower >= 2
    bound = 0
    powers = {0: ONE}
    while lower**(bound+1) <= leading*large:
        bound += 1
        powers[bound] = K.mul(powers[bound-1], u)
        powers[-bound] = conjugate(powers[bound])

    short = min(large, 200) if cheap and K.ds[1] not in (16,20) else large
    # Binary size of each positive real entry up to one.
    def dyadic(x):
        b = K.floor_quadratic(plus(x, conjugate(x))).bit_length()-1
        return b if K.sign(minus(x,ONE)) >= 0 else -b
    logs = {x:(dyadic(x),dyadic(rotate(x))) for x in powers.values()}

    tab = [(*pell_bounds(x, v, large), (u0, v, 0, 0))
           for _, u0, v, x in quadratic_rays(K.d, leading*large, large)]
    for a, h in product(powers.values(), repeat=2):
        i,j = logs[a]
        k,l = logs[h]
        if abs(j-k)>2+short.bit_length() or not -2<=i+l<=leading.bit_length()+2:
            continue
        r = K.mul(a, rotate(h))
        if K.sign(minus(r, ONE)) < 0:
            continue
        t = plus(r, conjugate(r))
        i = K.floor_quadratic(t)
        j = K.floor_quadratic(rotate(t))
        if i > leading+1 or j > short+1:
            continue
        for lo, hi, b in tab:
            if (lo*(j-1) > large**3*(i+1) or (j>small+1 and lo*(j-1) > large*(i+1)*small**2) or
                    large*(i-1) > hi*(j+1)*small**2):
                continue
            x, y, _, _ = K.raw(b, plus(t, scale(ONE, 2)))
            root = square_root(x*x-K.d*y*y)
            if root is not None:
                z = K.raw(K.raw(b, plus(ONE, r)), (x+root, -y, 0, 0))
                yield K.primitive(z)


def rays(K, leading, small, large):
    cheap = False
    assert 1 <= small <= large <= leading
    enum = cyclic_rays if K.cyclic else biquadratic_rays
    yield from enum(K, leading, small, large, cheap)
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

    def norm_lower(self):
        return tuple(self.trace(self.K.mul(u, u))+1-self.s for u in self.units)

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


def hnf(rows):
    """Row Hermite form via Euclidean division in successive columns."""
    A = [list(r) for r in rows]
    k = 0
    for i in range(len(A[0])):
        while True:
            candidates = [(abs(r[i]), j) for j, r in enumerate(A) if j >= k and r[i]]
            if not candidates:
                break
            _, j = min(candidates)
            A[k], A[j] = A[j], A[k]
            if A[k][i] < 0:
                A[k] = [-x for x in A[k]]
            for j, r in enumerate(A):
                if j != k and r[i]:
                    q = r[i]//A[k][i]
                    if q:
                        A[j] = [x-q*y for x, y in zip(r, A[k])]
            if all(not r[i] for r in A[k+1:]):
                k += 1
                break
        if k == len(A):
            break
    assert all(not any(r) for r in A[k:])
    return [tuple(r) for r in A[:k]]


@lru_cache(None)
def integral_basis(conductors, alternate=False):
    K = Field(conductors, alternate)
    rows = [v for v in product(range(0, 16, 4), *(range(16) for _ in range(3)))
            if K.integral(v)]
    assert len(rows)**2*K.disc == 4**4*prod(K.diagonal)
    return hnf(rows + [tuple(16*int(i == j) for j in range(4)) for i in range(4)])


def gram_schmidt(G):
    """Diagonal squared lengths and the usual coefficients below them."""
    n = len(G)
    R = [[Q(0)]*n for _ in range(n)]
    for i in range(n):
        for j in range(i+1):
            q = G[i][j]-sum(R[i][k]*R[j][k]*R[k][k] for k in range(j))
            R[i][j] = q if i == j else q/R[j][j]
        assert R[i][i] > 0
    return R


def reduce_basis(B, form):
    # Only integral transvections and exchanges are used.
    n = len(B)
    G = [[form(x, y) for y in B] for x in B]
    k = 1
    while k < n:
        R = gram_schmidt(G)
        for j in range(k-1, -1, -1):
            q = round(R[k][j])
            if q:
                B[k] = tuple(x-q*y for x, y in zip(B[k], B[j]))
                for i in range(n):
                    G[k][i] -= q*G[j][i]
                for i in range(n):
                    G[i][k] -= q*G[i][j]
                for i in range(j):
                    R[k][i] -= q*R[j][i]
                R[k][j] -= q
        if R[k][k] < (Q(3, 4)-R[k][k-1]**2)*R[k-1][k-1]:
            B[k], B[k-1] = B[k-1], B[k]
            G[k], G[k-1] = G[k-1], G[k]
            for row in G:
                row[k], row[k-1] = row[k-1], row[k]
            k = max(1, k-1)
        else:
            k += 1
    assert G == [[form(x, y) for y in B] for x in B]
    return gram_schmidt(G)


def sphere(B, form, interior=False):
    n = len(B)
    R = reduce_basis(B, form)
    x = [0]*n

    def recurse(i, remaining):
        if i < 0:
            if interior or remaining == 0:
                v = tuple(sum(a*b for a, b in zip(x, row)) for row in zip(*B))
                assert form(v, v) == 1-remaining
                yield v
            return
        c = sum((R[j][i]*x[j] for j in range(i+1, n)), Q(0))
        r = isqrt(int(remaining/R[i][i]))+1
        lo = -c//1
        for z in range(lo-r, lo+r+1):
            x[i] = z
            rest = remaining-R[i][i]*(z+c)**2
            if rest >= 0:
                yield from recurse(i-1, rest)
    yield from recurse(n-1, Q(1))


