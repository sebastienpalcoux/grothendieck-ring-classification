"""Two moving pairs over the Fibonacci ring, positive conjugate.

Elements of F are (a,b) = a+b*phi. Every square root is tested
algebraically or bounded outwards on a rational grid. We only need
the sum-of-squares estimates, not the individual conductors.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from math import isqrt
from fibquad import (ONE, ZERO, N, ROOT, add, scale, mul, div, norm, conj,
                     phi, integral, pos, tp)
from fibdual import alpha, beta, neg, sub, sq, mag, inside
from fibequal import (ints, fl, tr, small, box, root, dot, cross)
from integral import factors


def largest(*values):
    z = values[0]
    for w in values[1:]:
        if pos(sub(w, z)):
            z = w
    return z


def down(x):
    # Lower bound for sqrt(x) in the first embedding.
    assert not pos(neg(x))
    return Q(isqrt(fl(scale(x, 10**20))), 10**10)


def up(x):
    return down(x)+Q(1, 10**10)


def sf(a):
    assert a > 0
    k = 1
    for p, v in factors(a):
        if v % 2:
            k *= p
    return k


def field(z):
    """z is totally positive, nonsquare, and has square or 5-square norm.
    Return Delta, t, c, h. The relative basis is 1,(t+sqrt(Delta))/2.
    The two conductors nontrivial over F are c,h.
    """
    cyclic = isqrt(norm(z))**2 != norm(z)
    v = mul(z, conj(N)) if cyclic else z
    j = isqrt(norm(v))
    assert j*j == norm(v)
    m = sf(tr(v)+2*j)
    if m % 5 == 0:
        m //= 5
    if cyclic:
        l = m if m % 4 == 3 else 4*m
        return scale(N, l), phi(2) if l % 2 else ZERO, 5*l, 5*l
    assert m > 1
    l = m if m % 4 == 1 else 4*m
    return (l, 0), (l % 2, 0), l, 5*l


def shapes(B0=81, B1=256):
    for y in box(B0, B1):
        if not (tp(sub(y, (4, 0))) and pos(sub((B0, 0), y))
                and pos(sub((B1, 0), conj(y)))):
            continue
        z = mul(y, sub(y, (4, 0)))
        k = norm(z)
        if isqrt(k)**2 != k and isqrt(5*k)**2 != 5*k:
            continue
        if root(z) is None:
            yield y, field(z)


def positive_box(B, C):
    """0<w<=B and 0<w'<=C, positive integral bounds."""
    for j in range(-fl(div((C, 0), ROOT)), fl(div((B, 0), ROOT))+1):
        l = max(fl((0, -j)), fl((-j, j)))+1
        u = min(fl((B, -j)), fl((C-j, j)))
        for i in range(l, u+1):
            yield i, j


def exact_div(x, y):
    a, b = mul(x, conj(y))
    n = norm(y)
    if a % n == b % n == 0:
        return a//n, b//n


def lengths(y, data):
    D, t, c, h = data
    J0 = div(scale(y, 25), D)
    for W in positive_box(fl(J0)+1, fl(mul(phi(2), conj(J0)))+1):
        T = mul(W, D)
        if not tp(sub(T, y)):
            continue
        J = exact_div(sq(T), y)
        if J is None or exact_div(J, conj(J)) is None:
            continue
        if exact_div(J, D) is None:
            continue
        b = div(y, T)
        if not pos(sub(scale(b, 25), ONE)):
            continue
        p = mul(alpha, sub(ONE, b))
        if not inside(mul(ROOT, sub(conj(p), p))):
            continue
        Z = root(div(sub(sq(T), scale(J, 4)), D))
        if Z is None:
            continue
        if not integral(scale(sub(T, mul(t, Z)), Q(1, 2))):
            continue
        yield T, Z, J


@lru_cache(None)
def triples(L):
    # Representatives are chosen up to permutation only.
    s = sorted(small(L))
    ans = []
    for i, a in enumerate(s):
        w = sub(L, sq(a))
        for b in s[i:]:
            c = root(sub(w, sq(b)))
            if c is None:
                continue
            for v in ((c, neg(c)) if c != ZERO else (c,)):
                if b <= v:
                    ans.append((a, b, v))
    return ans


def gram(data, T, Z):
    """v^2=W, u^2=L, u.v=Z, u=t v mod 2.
    We can order v first. For fixed u[0], the dot product and
    the determinant in the last two coordinates then determine u.
    """
    D, t, c, h = data
    W = ints(div(T, D))
    L = sub(T, (4, 0))
    values = list(small(L))
    for v in triples(W):
        if v[2] == v[1] == ZERO:
            v = v[1], v[2], v[0]
        j = add(sq(v[1]), sq(v[2]))
        assert tp(j)
        for r in values:
            if not integral(scale(sub(r, mul(t, v[0])), Q(1, 2))):
                continue
            p = sub(Z, mul(r, v[0]))
            q = root(sub(mul(sub(L, sq(r)), j), sq(p)))
            if q is None:
                continue
            for f in ((q, neg(q)) if q != ZERO else (q,)):
                u1 = exact_div(sub(mul(p, v[1]), mul(f, v[2])), j)
                u2 = exact_div(add(mul(p, v[2]), mul(f, v[1])), j)
                if u1 is None or u2 is None:
                    continue
                u = r, u1, u2
                if not all(integral(scale(sub(a, mul(t, b)), Q(1, 2)))
                           for a, b in zip(u, v)):
                    continue
                assert dot(u, u) == L and dot(u, v) == Z and dot(v, v) == W
                yield u, v


def initial(y, J, a, P):
    # M is a lower bound on A_0^2. Use the reciprocal budget to
    # bound A_1^2 from above and then improve M by the norm twice.
    G = norm(a)**2*norm(J)
    m = largest(y, conj(y), (down((G, 0)), 0))
    z = mul(sq(sub(alpha, P)), sub(ONE, div((4, 0), y)))
    budget = Q(3, 40)-tr(z)
    for _ in range(2):
        rem = sub((budget, 0), mul(sq(P), sub(ONE, div((4, 0), m))))
        if pos(neg(rem)):
            return
        m = largest(m, scale(sub(ONE, div(rem, sq(conj(P)))), Q(G, 4)))
    return m


def low_q(P):
    s = tr(P)
    return max(abs(2*s-1), 3*(s*s+(1-s)**2)-1-s)


def low_diff(P):
    return largest(ZERO, sub(scale(sub(conj(P), P), 4), div((3, 0), ROOT)))


def cost(m, a, P, U):
    # Lower bound for (2 delta p_N + delta y_N)^2 at place zero.
    x = add(scale(P, 2), U)
    assert not pos(neg(x))
    u = down(sub(ONE, div((4, 0), m)))
    v = up(div(scale(mul(a, sq(beta)), 12), m))
    return sq(largest(ZERO, sub(scale(x, u), (v, 0))))


def compatible(data, T, Z, J, a, P, m, u, v, cnt):
    D, t, c, h = data
    w = cross(u, v)
    for i in range(3):
        if w[i] == ZERO:
            # This coordinate is constant on the dimension pair.
            num = sub(mul(mul(D, Z), v[i]), mul(T, u[i]))
            val = div(num, scale(sub(J, T), 2))
            if not pos(sub(mag(val), phi(1))):
                return False
    cnt['all coordinates'] += 1
    s = add((2, 0), *u)
    r = add(*v)
    S = div(sub(mul(T, s), mul(mul(D, Z), r)), scale(J, 2))
    U = mul(beta, sub(ONE, S))
    if not (inside(mul(ROOT, sub(U, conj(U)))) and low_q(P) <= tr(U) <= 1):
        return False
    if pos(sub(low_diff(P), sub(U, conj(U)))):
        return False
    cnt['moments'] += 1
    W = add(scale(mul(alpha, Z), 2),
            scale(mul(beta, sub(mul(Z, s), mul(T, r))), Q(1, 2)))
    residual = tr(mul(D, sq(div(W, J))))
    return not pos(sub(add((residual, 0), cost(m, a, P, U)), (Q(1, 3), 0)))


def run():
    cnt = Counter()
    for y, data in shapes():
        cnt['shapes'] += 1
        for T, Z, J in lengths(y, data):
            cnt['lengths'] += 1
            a = sub(ONE, div(y, T))
            P = mul(alpha, a)
            m = initial(y, J, a, P)
            if m is None:
                continue
            cnt['reciprocals'] += 1
            U = scale(add((low_q(P), 0), low_diff(P)), Q(1, 2))
            if pos(sub(cost(m, a, P, U), (Q(1, 3), 0))):
                continue
            cnt['traces'] += 1
            for u, v in gram(data, T, Z):
                cnt['Gram'] += 1
                assert not compatible(data, T, Z, J, a, P, m, u, v, cnt)
    assert (cnt['shapes'], cnt['traces'], cnt['moments']) == (135, 49, 145)
    print('Moving lengths with positive conjugate', dict(cnt), 'survivors 0')


if __name__ == '__main__':
    run()
