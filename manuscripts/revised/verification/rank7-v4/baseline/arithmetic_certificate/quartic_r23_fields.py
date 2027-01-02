"""Exact projective dimension rays for the rank-seven quartic descent.

Coordinates of elements of the maximal order use denominator 16.
Raw bilinear multiplication and the elementary symmetric functions
act on numerator tuples.  The integral operations restore the scale.
For the proof and the notation see quartic_compact_rays.tex.
"""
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


def admissible(ds):
    a,b,c = ds
    if a<=12:
        return True
    # Relative discriminant inequality, all quantities scaled by B.
    B = 100000
    cyclic = b==c
    def cap(d,order=2,m2=1):
        return isqrt(B*B*m2*gcd(d,order)//d)+1
    def gap(d,m2=1):
        if d==24:
            return 150  # .0015
        return max(0,(2*B//5-cap(d,4,m2))//4)
    hi = 2*cap(b) if cyclic else cap(b)+cap(c)
    hj = cap(a)+(cap(b,2,2) if cyclic else max(cap(b),cap(c)))
    gaps = [gap(a),gap(b,2 if cyclic else 1),gap(c,2 if cyclic else 1)]
    l = min(gaps)
    # q_i and q_j sum to at least twice the maximum gap.
    return a*(hi*hj)**2 >= 16*b*c*(l*(2*max(gaps)-l))**2


def positive(ds):
    a,b,c=ds
    # Upper bounds with 10^-6 precision, including sqrt(2) at a cyclic generator.
    M=10**6
    n=4*a*b*c
    coeff=[isqrt(M*M//d)+1 for d in ds]
    caps=[isqrt((2 if b==c and i else 1)*M*M//d)+1 for i,d in enumerate(ds)]
    def H(i,d):
        if d%2==0:
            return 4*coeff[i]
        if b==c and i:
            return isqrt(17*M*M//d)+1 if a%8==5 else 5*coeff[i]
        return (3 if d%8==5 else 5)*coeff[i]
    D=isqrt(isqrt(n))
    for _ in range(9):
        fl=sorted(max((2*M//5-r)//4,(2*M//5-r)//2-(M+D-1)//D) for r in caps)
        assert fl[0]>0
        u,v,w=fl
        D=max(D,isqrt(n*v*w)//M,n*u*v*max(w,2*M//5-(M+D-1)//D-u-v)//M**3)
    if 4*M+D*sum(coeff)<2*M*D//5:
        return False
    return 20*M+D*(sum(H(i,d)for i,d in enumerate(ds))+4*(isqrt(6*M*M//D)+1))>=213*M*D//100


def allow(ds):
    return admissible(ds) or positive(ds)


def fields(limit=625):
    bi,cyc = set(),set()
    ns = [n for n in range(1,limit) if squarefree(n)]
    for k in ns[1:]:
        a = quadratic_disc(k)
        if a>=limit:
            continue
        for n in ns[1:]:
            b=quadratic_disc(n)
            c=quadratic_disc(k*n//gcd(k,n)**2)
            if a<b<limit and b<c and allow((a,b,c)):
                bi.add((a,b,c))
        if not all(k%p for p in range(3,k+1,4)):
            continue
        for n in ns:
            if gcd(n,k)!=1:
                continue
            if k%2==0:
                b=2*a*n
            elif n%2==1 and (k%8==1)==(n%4==1):
                b=a*n
            else:
                b=4*a*n
            if b<limit and allow((a,b,b)):
                cyc.add((a,b,b))
    assert (len(bi),len(cyc))==(504,56)
    print("Fields",len(bi),len(cyc))
    # Both orientations of the quartic character at 40,80 are excluded
    # by the simultaneous projection argument in the text.
    assert not positive((40,80,80))
    cyc.remove((40,80,80))
    return sorted(bi|cyc,key=lambda ds:(prod(ds),ds))


def cyclic_data(ds):
    d,c,_=ds
    h,l={5:(1,2),8:(2,2),13:(3,2),17:(4,1),41:(4,5)}[d]
    assert h*h+l*l==d
    if d%2==0:
        r=c//2
    else:
        r=(2 if d in (5,13) else 1)*(c if c%2 else c//4)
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
    def __init__(self, conductors):
        self.ds = conductors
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
            r,s,t,h,l = cyclic_data(conductors)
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
        u, v = {5: (3, 1), 8: (6, 2), 12: (4, 1), 13: (11, 3)}[d]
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
    (17,85):(25156,6080,3824,464),
    (17,17):(13,1,3,-1),
    (13,39):(9,1,1,0),
    (13,52):(48,12,12,4),
    (41,41):(37,5,7,3),
    (13,104):(3532,864,612,228),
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
def relative_generator(ds):
    K = Field(ds)
    d, c, _ = ds
    wit = WITNESS[c] if d in (5,8) else EXTRA[d,c]
    u = scale(wit, 4)
    assert K.integral(u) and K.mul(u, conjugate(u)) == ONE
    assert K.sign(minus(u, ONE)) > 0 and all(K.sign(z) > 0 for z in K.orbit(u))
    x, y, _, _ = wit
    assert y > 0 and x*d**2 < c**4
    # A nontrivial binary kernel would contain (1,1).
    w = K.mul(u, rotate(u))
    a, b, z, t = divide(plus(plus(w, conjugate(w)), scale(ONE, 2)), 8)
    assert z == t == 0 and (a*a - d*b*b) % 4 == 0
    n = square_root((a*a - d*b*b)//4)
    assert n is None or square_root(a+2*n) is None
    for p in primes(63)[1:]:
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
    u = relative_generator(K.ds)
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


def rays(K, leading, small, large, cheap=False):
    assert 1 <= small <= large <= leading
    enum = cyclic_rays if K.cyclic else biquadratic_rays
    yield from enum(K, leading, small, large, cheap)
