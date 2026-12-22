"""Explicit square classes and the low valuations at conductor 140."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import isqrt

from octic_units import I as Interval

G = range(8)
J = range(4)
ZERO = (0,)*8
ONE = (1, 1, 1, 1, 0, 0, 0, 0)
Z = ONE[4:]+ONE[:4]
Y = ZERO[:4]+(F(-1, 7), 0, F(1, 7), 0)
A = next(a for a in range(1, 512, 4) if (a*a+7) % 512 == 0)


def add(x, y, k=1):
    return tuple(a+k*b for a, b in zip(x, y))


def scale(x, k):
    return tuple(k*a for a in x)


def mod(x, q):
    return tuple(a % q for a in x)


def fmul(x, y):
    a, b, c, d = x
    p, q, r, s = y
    i, j, k, l = a*p, b*q, c*r, d*s
    w, v = a*r+c*p, b*s+d*q
    e, f, g, h = a*q+b*p, b*r+c*q, c*s+d*r, d*p+a*s
    return (4*(i+k)+6*j+5*l-2*(e+g)+f+2*h-3*w-5*v,
            4*(j+l)+6*k+5*i-2*(f+h)+g+2*e-3*v-5*w,
            4*(k+i)+6*l+5*j-2*(g+e)+h+2*f-3*w-5*v,
            4*(l+j)+6*i+5*k-2*(h+f)+e+2*g-3*v-5*w)


def mul(x, y, q=0):
    a, b, c, d = x[:4], x[4:], y[:4], y[4:]
    u, v = fmul(a, c), fmul(b, d)
    w = fmul(add(a, b), add(c, d))
    t = add(u, v, 7)+add(w, add(u, v), -1)
    return mod(t, q) if q else t


def power(x, n, q=0):
    y = ONE
    while n:
        if n % 2:
            y = mul(y, x, q)
        n //= 2
        if n:
            x = mul(x, x, q)
    return y


def tr(x):
    return sum(x[:4])  # half of the absolute trace


def dual(x):
    def part(v):
        s = sum(v)
        return tuple(20*v[j]-15*v[j-2]-s for j in J)
    return part(x[:4])+scale(part(x[4:]), 7)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def gal(x, g):
    # sigma, h have labels 2,5.  The label 1 means h sigma^2.
    j = (g//2+2*(g % 2)) % 4
    p = x[4-j:4]+x[:4-j]
    r = x[8-j:]+x[4:8-j]
    return p+(scale(r, -1) if g % 2 else r)


NEG = tuple((2*(-(g//2) % 4)+g % 2) for g in G)


def quartic_products():
    # f_j=(1-(-1)^j r - 2 y_j z)/4,
    # r=2y^2-5, y_0=y, y_1=y^3-3y, y_{j+2}=-y_j.
    def poly(a, b):
        c = [0]*8
        for i, u in enumerate(a):
            for j, v in enumerate(b):
                t = (i % 4)+(j % 4)
                s = 4*((i//4+j//4) % 2)
                w = u*v*(7 if i >= 4 and j >= 4 else 1)
                while t >= 4:
                    c[s+t-4] -= 5*w
                    w *= 5
                    t -= 2
                c[s+t] += w
        return tuple(c)
    e = tuple(tuple(int(i == j) for j in G) for i in G)
    r = add(scale(e[2], 2), e[0], -5)
    t = [e[1], add(e[3], e[1], -3)]
    t += [scale(v, -1) for v in t]
    f = [scale(add(add(e[0], r, (-1)**(j+1)), poly(t[j], e[4]), -2), F(1, 4))
         for j in J]
    f += [poly(x, e[4]) for x in f]
    def expr(a):
        return tuple(dot(a, v) for v in zip(*f))
    assert expr(ONE) == e[0] and expr(Y) == e[1] and expr(Z) == e[4]
    for i in G:
        for j in G:
            x = mul(e[i], e[j])
            assert expr(x) == poly(f[i], f[j])
            assert tr(x) == dual(e[i])[j]
    assert all(gal(Y, g) == a for g, a in
               ((2, add(power(Y, 3), Y, -3)), (5, scale(Y, -1))))


# Twice the seven units as polynomials in y,z.  Also used in residue fields.
UNIT2 = ((-6, 0, 2, 0, 0, 0, 0, 0),
         (0, 2, 0, -1, -1, 0, 0, 0),
         (0, 4, 0, -1, -1, 0, 0, 0),
         (6, -6, -2, 2, 0, 0, 0, 0),
         (4, 2, -2, 0, 0, 0, 0, 0),
         (4, 3, -2, -1, -2, 0, 1, 0),
         (-6, 2, 2, -1, -1, 0, 0, 0))


def characteristic(x):
    # The elementary symmetric functions verify integrality and unit norm.
    s = [2*tr(power(x, i+1)) for i in G]
    c = [F(1)]
    for j in range(1, 9):
        z = -sum(c[i]*s[j-i-1] for i in range(j))/j
        assert z.denominator == 1
        c.append(z)
    assert abs(c[-1]) == 1


def generators():
    quartic_products()
    basis = [power(Y, j) for j in J]
    basis += [mul(Z, a) for a in basis]
    u = [tuple(dot(t, x)/F(2) for x in zip(*basis)) for t in UNIT2]
    for x in u:
        characteristic(x)
    # Images in the squareclass groups at split primes.
    W = {0}
    for p in (19, 199):
        assert all(p % a for a in range(2, isqrt(p)+1))
        for y in range(p):
            if (y**4-5*y*y+5) % p:
                continue
            for z in range(p):
                if (z*z-7) % p:
                    continue
                b = [y**j*z**i for i in range(2) for j in J]
                v = [-1]+[dot(t, b)*pow(2, -1, p) for t in UNIT2]
                assert all(x % p for x in v)
                m = sum(1 << i for i, x in enumerate(v)
                        if pow(x, (p-1)//2, p) == p-1)
                W |= {x ^ m for x in W}
    assert len(W) == 256
    return [scale(ONE, -1), add(scale(ONE, 3), Z, -1), Y, Z]+u


def signatures():
    w, z = Interval(5).sqrt(), Interval(7).sqrt()
    y, t = ((5+w)/2).sqrt(), ((5-w)/2).sqrt()
    sig = [0]*11
    for i, (a, b) in enumerate(product((y, t, -y, -t), (z, -z))):
        basis = [Interval(1), a, a*a, a*a*a]
        basis += [x*b for x in basis]
        V = [Interval(-1), 3-b, a, b]+[dot(x, basis) for x in UNIT2]
        for j, x in enumerate(V):
            assert x.lo > 0 or x.hi < 0
            if x.hi < 0:
                sig[j] |= 1 << i
    return sig


def residue_bits(p):
    # At five use z^2=7 and y=0.  At seven use z=0,
    # y^4-5*y^2+5=0.  For a uniformizer test its unit part 1.
    n = 2 if p == 5 else 4
    def reduce(a):
        r = list(a)
        for i in range(len(r)-1, n-1, -1):
            if n == 2:
                r[i-2] += 7*r[i]
            else:
                r[i-2] += 5*r[i]
                r[i-4] -= 5*r[i]
        return tuple(t % p for t in r[:n])
    def times(a, b):
        c = [0]*(2*n-1)
        for i, x in enumerate(a):
            for j, y in enumerate(b):
                c[i+j] += x*y
        return reduce(c)
    one = (1,)+(0,)*(n-1)
    u = (0, 1)+(0,)*(n-2)
    v = (0,)*n
    y, z = (v, u) if p == 5 else (u, v)
    b = [one, y, times(y, y), times(times(y, y), y)]
    b += [times(z, a) for a in b]
    units = [scale(one, -1), add(scale(one, 3), z, -1),
             one if p == 5 else y, z if p == 5 else one]
    units += [tuple(dot(r, a)*pow(2, -1, p) for a in zip(*b)) for r in UNIT2]
    bits = []
    for a in units:
        r = one
        for x in bin((p**n-1)//2)[2:]:
            r = times(r, r)
            if x == '1':
                r = times(r, a)
        assert r == one or r == mod(scale(one, -1), p)
        bits.append(int(r != one))
    return bits


def squareclasses():
    sig, b, c = signatures(), residue_bits(5), residue_bits(7)
    result = []
    count = 0
    for v in product(range(2), repeat=len(sig)):
        t = 0
        for x, s in zip(v, sig):
            if x:
                t ^= s
        if t:
            continue
        count += 1
        if (v[2] or dot(v, b) % 2) and (v[3] or dot(v, c) % 2):
            result.append(v)
    print('Positive classes and Hasse survivors', count, len(result))
    assert (count, len(result)) == (16, 10)
    return result


def reduceq(x, q):
    return tuple(F(a).numerator*pow(F(a).denominator, -1, q) % q for a in x)


def normalize(x, q):
    j = next(a for a in x if a % 2)
    return mod(scale(x, pow(j, -1, q)), q)


def projective(q, gens, classes):
    G = [reduceq(x, q) for x in gens]
    H = [power(x, 15, q) for x in G]
    H[1] = G[1]  # 3-z, which is not a unit
    V = {ONE}
    for i in [2]+list(range(4, 11)):
        x = normalize(mul(H[i], H[i], q), q)
        while x not in V:
            V |= {normalize(mul(v, x, q), q) for v in V}
            x = normalize(mul(x, x, q), q)
    assert len(V) == {8: 256, 16: 16384}[q]
    for idx, c in enumerate(classes):
        x = ONE
        for a, t in zip(H, c):
            if t:
                x = mul(a, x, q)
        W = {normalize(mul(x, v, q), q) for v in V}
        yield idx, c[1], [a for a in W if tr(a) % q == 0]


def divpi(x):
    a, b = x[:4], x[4:]
    y = add(a, b, -7)+add(b, a, -1)
    assert all(t % 2 == 0 for t in y)
    return tuple(t//2 for t in y)


def inverse(x, q):
    y = ONE
    n = 1
    while n < 2*q:
        y = mul(y, add(scale(ONE, 2), mul(y, x, q), -1), q)
        n *= 2
    assert mul(x, y, q) == ONE
    return y


def data(x, j, q):
    a = inverse(divpi(x) if j else x, q)
    V = [gal(x, g) for g in G]
    U = [mul(a, divpi(t) if j else t, q) for t in V]
    for i in range(1, 8):
        b = dual(V[i])
        if any(dot(b, r) % q for r in U[i:]):
            return None
    return a, U


def obstruction(x, j, q):
    # Use U modulo 2q to compute the moments one digit further.
    z = inverse(divpi(x) if j else x, 2*q)
    U = [mul(z,
             divpi(gal(x, g)) if j else gal(x, g), 2*q) for g in G]
    for a in range(1, 8):
        v = dual(gal(x, a))
        for b in range(a, 8):
            if (dot(v, U[b])-tr(x)) % (2*q) == 0:
                continue
            t = add(gal(U[b], NEG[a]), gal(U[a], NEG[b]))
            d = add(add(t, mul(U[a], U[b], 2), -1), ONE, -1)
            if not any(mod(d, 2)):
                return True
    return False


@lru_cache(None)
def candidates(q, j):
    result = []
    for a1 in range(q//4+1, 3*q//8+1):
        for a0 in range(q+1):
            a2 = q-a0-2*a1
            r5, r35 = 1-F(4*a1, q), F(a0-a2, q)
            if not F(1, 2) < r35 <= 1 or (r5 == F(-1, 4) and r35 != 1):
                continue
            a = (a0, a1, a2, a1)
            for b0, b1, b2 in product(range(-q//2, q//2+1), repeat=3):
                if max(abs(b0+b2)+2*abs(b1), abs(b0-b2)) > q//2:
                    continue
                b = (b0, b1, b2, b1)
                if len({(t-u) % 2 for t, u in zip(a, b)}) != 1:
                    continue
                if j and (a0-b0) % 2:
                    continue
                if j and len({v % 2 for v in a+b}) != 1:
                    continue
                gamma = a+scale(b, pow(A, -1, 2*q))
                z = [gal(gamma, g) for g in G]
                rows = [mul(gamma, divpi(x) if j else x, q) for x in z]
                result.append((r5 == F(-1, 2), r35 == 1, dual(gamma), rows))
    return result


def low(x, j, q, z, U):
    s = (x[0]-x[1]+x[2]-x[3]) % q == q//2
    t = all((x[i]+x[i-1 if i else 3]) % q == 0 for i in J)
    b = dual(z)
    for half, fixed, g, rows in candidates(q, j):
        if (half and not s) or (fixed and not t):
            continue
        if any(dot(g, u) % q for u in U[1:]):
            continue
        assert any(dot(b, a) % q for a in rows), (x, j, q, g)


def run():
    gens, classes = generators(), squareclasses()
    for q in (8, 16):
        totals = []
        for i, j, X in projective(q, gens, classes):
            n = m = 0
            for x in X:
                pair = data(x, j, q)
                if pair is None:
                    continue
                n += 1
                low(x, j, q, *pair)
                if q == 16 and not obstruction(x, j, q):
                    m += 1
                    assert j == 0 and i in (2, 3, 4)
            totals.append((n, m))
        if q == 8:
            assert totals == [(64, 0)]*5+[(32, 0)]+[(12, 0)]*4
        else:
            assert totals == ([(0, 0)]*2+[(1024, 256)]*2+
                              [(1024, 1024), (1024, 0)]+[(384, 0)]*4)
        print('Modulus, paired classes, classes lifting through the derivative test',
              q, totals)
    print('Conductor 140 requires an integral valuation at least six')


if __name__ == '__main__':
    run()
