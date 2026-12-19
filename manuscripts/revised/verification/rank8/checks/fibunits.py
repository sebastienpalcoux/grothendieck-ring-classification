"""Two quartic signed orbits over Fibonacci. Exact unit and quotient test.

The pairs of integer coordinates use 1,phi. The four-coordinate
representation, with denominator 16, is that of quartic_field.py.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import gcd, isqrt, prod
from fibmoving import (ONE, ZERO, ROOT, N, alpha, add, sub, neg, scale, mul,
                       sq, conj, norm, tr, div, exact_div, integral, pos, tp,
                       phi, root, inside, fl, ints)
from fibheight import budget
from fibcross import index
import quartic_field as kf


BI = (8, 12, 13, 17, 21, 24, 28, 44, 56)
CY = (15, 20, 35, 40)
FOUR = (4, 0)


def field(d):
    return kf.Field((5, d, 5*d if d in BI else d))


def delta(d):
    return (d, 0) if d in BI else scale(N, d//5)


def biquadratic(d, limit):
    """Recover X=2+lambda+1/lambda using the two quadratic norms."""
    def traces(k):
        return [2]+[u for u, v in kf.positive_pell(k, limit+1)]
    for u, v in product(traces(d), traces(5*d)):
        t, s = (u+2)*(v+2), (u-2)*(v-2)
        h, j = isqrt(t), isqrt(s//5)
        if h*h != t or 5*j*j != s or (h-j) % 2:
            continue
        x = 2+(h-j)//2, j
        yield x
        if j:
            yield conj(x)


def cyclic(d, limit):
    K = field(d)
    u = kf.relative_generator(K.ds)
    l = K.floor_quadratic(kf.plus(u, kf.conjugate(u)))-1
    assert l >= 2
    powers = {0: kf.ONE}
    j = 0
    while l**(j+1) <= limit:
        j += 1
        powers[j] = K.mul(powers[j-1], u)
        powers[-j] = kf.conjugate(powers[j])
    # Replacing both exponents by their negatives gives the same X.
    for i in range(j+1):
        for k in range(-j if i else 0, j+1):
            a, b, _, _ = K.mul(powers[i], kf.rotate(powers[k]))
            assert b % 4 == 0 and (a-b) % 8 == 0
            yield 2+(a-b)//8, b//4


def shapes(d, which):
    hi, lo = (10**70, 1024) if which == 0 else (10**26, 10**26)
    method = biquadratic if d in BI else cyclic
    out = set()
    for x in method(d, hi*lo):
        if which and x == FOUR:
            continue
        if any(not pos(sub((hi, 0), z)) for z in (x, conj(x))):
            continue
        if not any(pos(sub((lo, 0), z)) for z in (x, conj(x))):
            continue
        if root(div(mul(x, sub(x, FOUR)), delta(d))) is None:
            continue
        assert x == FOUR or tp(sub(x, FOUR))
        out.add(x)
    return sorted(out)


def directions(v, m):
    """The primitive positive directions w with 1/m < w/w' <= phi^2."""
    if not pos(v):
        v = neg(v)
    if not pos(conj(v)):
        v = mul(v, phi(1))
    while pos(sub(v, mul(conj(v), phi(2)))):
        v = mul(v, phi(-2))
    while not pos(sub(mul(v, phi(2)), conj(v))):
        v = mul(v, phi(2))
    while pos(sub(scale(v, m), conj(v))):
        assert tp(v) and gcd(*v) == 1
        yield v
        v = mul(v, phi(-2))


def records(d, which):
    for x in shapes(d, which):
        h = gcd(*x)
        w = x[0]//h, x[1]//h
        e = int(isqrt(norm(w))**2 != norm(w))
        u = root(exact_div(w, N) if e else w)
        assert u is not None
        assert x == scale(mul(N if e else ONE, sq(u)), h)
        big = tuple(not pos(sub((289, 0), v)) for v in (x, conj(x)))
        # The two directions account for both square classes 1 and 5.
        entries = []
        for v, j in [(u, 5), (mul(u, N), 1)]:
            for a, b in directions(v, 4000 if which else 680):
                entries.append((a, b, j*h*b*b))
        yield x, h, e, norm(x), big, entries


def rational(h, k):
    # When both directions are rational, a=m/l> .086 in lowest terms.
    for m in range(1, isqrt(h)+1):
        if h % (m*m):
            continue
        for l in range(m+1, 12*m):
            if gcd(m, l) != 1 or k % ((l-m)**2):
                continue
            r, rem = divmod(h*(l-m)**2, k*m**2)
            if not rem:
                yield (Q(m, l), 0), r


def pairs(d, count):
    X, Y = list(records(d, 0)), list(records(d, 1))
    count["X"] += len(X)
    count["Y"] += len(Y)
    for (x, h, e, g, M, A), (y, k, i, f, W, B) in product(X, Y):
        if e != i or (M[0] and W[0]) or (M[1] and W[1]):
            continue
        if g*12500**2 < f or g > f*15000000000**2:
            continue
        if isqrt(h*k)**2 != h*k and isqrt(5*h*k)**2 != 5*h*k:
            continue
        count["pairs"] += 1
        for (u, v, j), (p, q, l) in product(A, B):
            if v == q == 0:
                for a, r in rational(h, k):
                    count["rational"] += 1
                    yield x, y, a, r
                continue
            if v*q >= 0 or j % l or j > 4000000*l:
                continue
            w = gcd(v, q)
            if k % ((v//w)**2) or h % ((q//w)**2):
                continue
            t = u*q-v*p
            count["irrational"] += 1
            yield x, y, (Q(u*q, t), Q(v*q, t)), j//l


def compatible(d, x, y, a, r, count):
    b = sub(ONE, a)
    assert tp(a) and tp(b)
    P = mul(alpha, a)
    if tr(P) <= Q(86, 1000) or not inside(mul(ROOT, sub(conj(P), P))):
        return
    if not pos(sub(P, (Q(41, 100000), 0))) or not pos(sub(scale(b, 4000), ONE)):
        return
    D = delta(d)
    if (r*norm(a))**2*norm(D) >= 4*(1+min(fl(x), fl(conj(x))))**2:
        return
    T, L = div(x, a), div(y, b)
    J, K = div(T, a), div(L, b)
    if not all(integral(div(z, D)) for z in (T, L, J, K)):
        return
    assert norm(J) == r*r*norm(K)
    count["divisible"] += 1
    # Average of the two reciprocal estimates.
    z = tr(mul(sq(P), sub(ONE, div(FOUR, x))))
    z += tr(mul(sq(sub(alpha, P)), sub(ONE, div(FOUR, y))))
    if z > budget(d, 5*d if d in BI else d)[0]:
        return
    u = root(div(sub(sq(T), scale(J, 4)), D))
    v = root(div(sub(sq(L), scale(K, 4)), D))
    if u is None or v is None or root(div(J, K)) is None:
        return
    t0 = ZERO if d % 2 == 0 else ONE if d in BI else phi(2)
    if any(not integral(scale(sub(l, mul(t0, w)), Q(1, 2)))
           for l, w in [(T, u), (L, v)]):
        return
    count["lengths"] += 1
    return r, ints(T), ints(L), ints(J), u, v


def embed(x):
    a, b = x
    return 16*a+8*b, 8*b, 0, 0


def length(K, T, z):
    d = K.ds[1]
    f = (0, 0, 8 if d in (15, 35) else 16, 0)
    assert K.mul(f, f) == embed(delta(d))
    w = kf.divide(kf.plus(embed(T), K.mul(embed(z), f)), 2)
    assert K.integral(w)
    return w


def absolute_norm(K, t):
    n, rem = divmod(K.elementary(t)[-1], 16**4)
    assert not rem
    return n


def quotient(K, a, b):
    h = 16*absolute_norm(K, b)
    x = K.raw(a, K.adjugate(b))
    if all(i % h == 0 for i in x):
        v = kf.divide(x, h)
        if K.integral(v):
            return v


def modes(K, v):
    n = absolute_norm(K, v)
    return tuple(Q(z, 32*n*n) for z in kf.fourier_num(K, K.adjugate(v)))


def ceil_ratio(K, a, b):
    # Strict integer upper bound.
    l, h = 0, 1
    while K.sign(kf.minus(a, kf.scale(b, h))) >= 0:
        l, h = h, 2*h
    while l+1 < h:
        t = (l+h)//2
        if K.sign(kf.minus(a, kf.scale(b, t))) >= 0:
            l = t
        else:
            h = t
    return h


def signed(K, count):
    d = K.ds[1]
    for data in pairs(d, count):
        w = compatible(d, *data, count)
        if not w:
            continue
        r, T, L, J, u, v = w
        if norm(J) % 2:
            continue
        E = K.mul(embed(N), length(K, T, u))
        F = K.mul(embed(N), length(K, L, v))
        costs = tuple(x+y for x, y in zip(modes(K, E), modes(K, F)))
        if any(c*z > (4 if c % 2 == 0 else 1)
               for c, z in zip(K.ds[1:], costs[1:])):
            continue
        g = E
        for z in K.orbit(E):
            if K.sign(kf.minus(z, g)) > 0:
                g = z
        limits = (1,)+tuple(ceil_ratio(K, x, b)
                            for x, b in zip(K.orbit(g)[1:], K.orbit(embed(N))[1:]))
        count["signed"] += 1
        yield r, E, F, g, limits, costs


def candidates(K, bound, cap):
    """Point the largest conjugate of each primitive ray first,
    then try all translates, including ties."""
    seen = set()
    for w, n in kf.rays(K, *([bound**4]*3)):
        if n > cap or w[0] > 4*bound:
            continue
        for l in range(1, 1+min(4*bound//w[0], isqrt(isqrt(cap//n)))):
            for v in K.orbit(kf.scale(w, l)):
                if v in seen:
                    continue
                seen.add(v)
                if kf.conjugate(v) == v or K.sign(kf.minus(v, kf.ONE)) >= 0:
                    continue
                if any(K.sign(kf.minus(x, v)) < 0 for x in K.orbit(v)):
                    continue
                assert K.integral(v) and K.sign(v) > 0
                assert n*l**4 == absolute_norm(K, v)
                yield v, n*l**4, index(K, v)


def dominates(K, D, E, F):
    if any(K.sign(kf.minus(D, x)) <= 0 for x in K.orbit(D)[1:]+K.orbit(E)):
        return False
    for i in (1, 2, 3):
        u = quotient(K, D, K.orbit(D)[i])
        assert u is not None
        for w in (D, E, F):
            z = quotient(K, w, K.orbit(w)[i])
            if z is None:
                return False
            for y in K.orbit(z):
                if K.sign(kf.minus(u, y)) < int(i == 1 and w == E):
                    return False
    return True


def ordinary(K, xi, data, count):
    r, E, F, g, limits, costs = data
    d = K.ds[1]
    nE = absolute_norm(K, E)
    for v, n, m in xi:
        if m % r or nE % n:
            continue
        if any(K.sign(kf.minus(x, kf.scale(kf.ONE, h))) >= 0
               for x, h in zip(K.orbit(v), limits)):
            continue
        count["index"] += 1
        D = quotient(K, g, v)
        if D is None or absolute_norm(K, D) % 2:
            continue
        w = quotient(K, D, embed(N))
        if w is None or not dominates(K, D, E, F):
            continue
        count["Perron"] += 1
        t = kf.plus(w, kf.conjugate(w))
        j = K.mul(w, kf.conjugate(w))
        if any(quotient(K, z, embed(delta(d))) is None for z in (j, t)):
            continue
        if any(K.sign(z) <= 0 for z in K.orbit(kf.minus(j, t))):
            continue
        count["ordinary"] += 1
        a = modes(K, D)
        if any(c*(cost+2*p) > 4 for c, cost, p in zip(K.ds[1:], costs[1:], a[1:])
               if c % 2 == 0):
            continue
        count["last"] += 1
        yield D, a[0]


def run():
    totals, fields = Counter(), []
    for d in BI+CY:
        K = field(d)
        count = Counter()
        items = list(signed(K, count))
        if items:
            bound = max(sum(t[4]) for t in items)
            cap = max(prod(t[4]) for t in items)
            xi = list(candidates(K, bound, cap))
            for record in items:
                for D, w in ordinary(K, xi, record, count):
                    assert d == 20 and D == (20800, 9280, 7872, 4864)
                    assert w == Q(5, 16) and 5*w > 1
            fields.append((d, len(items), bound, cap, count["ordinary"], count["last"]))
        totals += count
    assert totals["last"] == 2
    print("Fibonacci units, totals", dict(totals))
    print("Fibonacci units (d, signed, trace, norm, ordinary, last)", fields)


if __name__ == "__main__":
    run()
