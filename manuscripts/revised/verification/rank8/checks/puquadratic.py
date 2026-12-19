"""Exact quadratic dimension planes. Elements are (a+b sqrt(c))/2.

The positive unit has trace T. Its trace minus two has squarefree part A.
L clears the orthogonal projector and U is the scaled reciprocal trace.
"""
from collections import defaultdict
from functools import cache
from itertools import combinations_with_replacement as reps
from math import isqrt


@cache
def sf(n):
    """Squarefree part for small positive integers."""
    assert n > 0
    i, r = 2, 1
    while i*i <= n:
        while n % (i*i) == 0:
            n //= i*i
        if n % i == 0:
            r *= i
            n //= i
        i += 1
    return n*r


def integral(a, b, c):
    return (a-c*b) % 2 == 0


def divides(a, b, C, E, c):
    """Test whether (C,E)/(a,b) is integral."""
    n = (a*a-c*b*b)//4
    x, r = divmod(C*a-c*E*b, 2*n)
    y, s = divmod(E*a-C*b, 2*n)
    return r == s == 0 and integral(x, y, c)


def positions(c, T, L, U, A):
    """List all possibilities (v,x,a,b) for one nonunit position."""
    J = isqrt((T-2)//A)
    Z = isqrt((T*T-4)//c)
    assert Z*Z*c == T*T-4 and A*J**2 == T-2
    C, r = divmod((T+2)*L, U)
    E, s = divmod(Z*L, U)
    if r+s or not integral(C, E, c):
        return
    M = isqrt(U*(L-U))
    for v in range(1, isqrt((U*L-1)//A)+1):
        b, r = divmod(v*Z, J*U)
        if r:
            continue
        q = A*J*v
        if (c*b*U-q) % 2:
            continue
        for x in range((M+(c*b*U-q)//2) % U-M, M+1, U):
            k = x*x+A*v*v
            if k >= U*L or k % U:
                continue
            a = (2*x+q)//U
            if a <= 0 or (a < 2 and b*b*c <= (2-a)**2):
                continue
            assert integral(a, b, c)
            if divides(a, b, C, E, c):
                yield v, x, a, b


def dimlists(L, U, A, options):
    """Join four and three positions on their Gram contributions."""
    if U*L % A:
        return
    V = [(y*y, x*x, x*y) for y, x, _, _ in options]
    Y, X = U*L//A, U*(L-U)
    M = defaultdict(list)
    for j, k, l in reps(range(len(V)), 3):
        y, x, t = [sum(r) for r in zip(V[j], V[k], V[l])]
        if y <= Y and x <= X and (Y-y)*(X-x) >= t*t:
            M[y, x, t].append((j, k, l))

    def rec(a, b, c, d, partial):
        if len(partial) == 4:
            for J in M.get((b, c, d), ()):
                if J[0] >= a:
                    yield tuple(options[i] for i in partial+J)
            return
        for i in range(a, len(V)):
            y, x, t = V[i]
            if (7-len(partial))*y > b:
                return
            if x <= c and (b-y)*(c-x) >= (d-t)**2:
                yield from rec(i, b-y, c-x, d-t, partial+(i,))

    yield from rec(0, Y, X, 0, ())


def planes(c, T, L, U, A):
    yield from dimlists(L, U, A, list(positions(c, T, L, U, A)))


@cache
def vectors(n, r):
    """Integral n-tuples with squared length r, for small r."""
    if n == 0:
        return [()] if not r else []
    return [(x,)+y for x in range(-isqrt(r), isqrt(r)+1)
            for y in vectors(n-1, r-x*x)]


def orth(D, f):
    """Integral rows of length squared f, first coordinate 1 (suppressed)."""
    for z in vectors(7, f-1):
        if (sum(i*t[0] for i, t in zip(z, D)) == 0
                and sum(i*t[2] for i, t in zip(z, D)) == -2):
            yield z


def dot(x, y):
    return 1+sum(a*b for a, b in zip(x, y))


def fundamental_discriminant(c):
    if c < 5 or not (c % 4 == 1 or c % 16 in (8, 12)):
        return False
    d = c if c % 2 else c//4
    return sf(d) == d


@cache
def fundamental(c):
    """First trace >2 of a norm-one unit, by convergents of sqrt(c)."""
    assert fundamental_discriminant(c)
    if c <= 16:
        return {5: 3, 8: 6, 12: 4, 13: 11}[c]
    w = isqrt(c)
    x, y, z = 0, 1, w
    a, h, b, k = 0, 1, 1, 0
    bound = None
    while True:
        a, h = h, a+h*z
        b, k = k, b+k*z
        if bound is not None and h >= bound:
            return bound
        r = h*h-c*k*k
        if r == 1:
            bound = 2*h
        if r == 4:
            return h
        x = y*z-x
        y = (c-x*x)//y
        z = (w+x)//y


@cache
def info(T, c):
    """T-2=A J^2, T+2=B C^2 for a unit trace. No large factorization."""
    from math import gcd

    def sc(x):
        e = (x & -x).bit_length()-1
        return gcd(x >> e, c)*(2 if e % 2 else 1)

    A, B = sc(T-2), sc(T+2)
    J, C = isqrt((T-2)//A), isqrt((T+2)//B)
    assert A*J*J == T-2 and B*C*C == T+2
    return A, J, B, C


def trseq(c, bound):
    T = fundamental(c)
    x, y, n = 2, T, 1
    while y <= bound:
        yield n, y
        x, y, n = y, T*y-x, n+1
