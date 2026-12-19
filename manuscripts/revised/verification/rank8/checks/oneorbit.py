"""The one-pair calculation in quadratic degree and odd norm.

All dimensions and ranges come from the equations in the proof.
A fusion product is a vector on the seven nonunits. Its unit entry
is implicit (the Kronecker delta for self-dual objects).
"""

from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, combinations_with_replacement as multisets
from itertools import permutations, product
from math import isqrt, lcm

from integral import divisors

I = range(7)
pairs = tuple(multisets(I, 2))


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def spectra():
    """1 = 7/r + sum 1/f, f odd divisors of r, at most one three."""
    def fill(codes, x, low, multiple):
        a, c = x.numerator, x.denominator
        k = 6-len(codes)
        if k == 1:
            # a/c = 1/y + 7/r, so a*y-c = 7*c/(r/y).
            for j in divisors(7*c):
                y, rem = divmod(j+c, a)
                if rem or y < low or y % 2 == 0:
                    continue
                r = y*(7*c//j)
                if r % multiple == 0 and r*(r+4) % 49 == 0:
                    yield r, codes+(y,)
            return
        for y in range(max(low, c//a+1) | 1, (k+7)*c//a+1, 2):
            yield from fill(codes+(y,), x-Fraction(1, y), max(y, 5),
                            lcm(multiple, y))

    yield from fill((), Fraction(1), 3, 1)


@lru_cache(None)
def profiles(r):
    h = r*(r+4)//49
    radius = isqrt(28*(r-7))
    ids = []
    for a in range(max(1, (r-radius+6)//7) | 1, (r+radius)//7+1, 2):
        norm = (a*a-h)//4
        if norm and r*h % norm == 0:
            ids.append(a)

    def fill(i, n, s, t):
        if n == 0:
            if s == t == 0:
                yield ()
            return
        if s*s > n*t:
            return
        for j in range(i, len(ids)):
            a = ids[j]
            for v in fill(j, n-1, s-a, t-a*a):
                yield (a,)+v

    return list(fill(0, 7, r, 7*h-4))


def shell(n, t):
    if not n:
        if not t:
            yield ()
        return
    for a in range(-isqrt(t), isqrt(t)+1):
        for rest in shell(n-1, t-a*a):
            yield (a,)+rest


def sums(A, M):
    """Integral character sums for each distinct codegree."""
    r = sum(A)
    codes = tuple(M)

    def fill(i, rows, w):
        f = codes[i]
        m = M[f]
        last = i+1 == len(codes)
        if last:
            if any(x*f % r for x in w):
                return
            candidates = [tuple(x*f//r for x in w)]
        else:
            candidates = shell(7, m*(f-m))
        for u in candidates:
            if sum(u) or dot(A, u) != -2*m or dot(u, u) != m*(f-m):
                continue
            if any(dot(v, u) != -M[y]*m for v, y in zip(rows, codes)):
                continue
            # Permute equal dimensions, then equal entries of the earlier sums.
            order = list(zip(A, *rows, u))
            if order != sorted(order):
                continue
            if last:
                yield rows+(u,)
            else:
                residual = tuple(x-y*r//f for x, y in zip(w, u))
                yield from fill(i+1, rows+(u,), residual)

    yield from fill(0, (), tuple((r-7*a)//2 for a in A))


def squares(A, M, C):
    """Diagonal entries p_{fi} of the unnormalized projections."""
    r = sum(A)
    codes = tuple(M)

    def fill(i, j, v):
        if j == len(C):
            if not v:
                yield ()
            return
        f = codes[j]
        m, c = M[f], C[j][i]
        for p in range((c*c+m-1)//m, v*f//r+1):
            if (p-c) % 2 or (m == 1 and p != c*c):
                continue
            for rest in fill(i, j+1, v-p*r//f):
                yield (p,)+rest

    budget = [(6*r-((7*a-r)//2)**2)//7 for a in A]
    for P in product(*(fill(i, 0, budget[i]) for i in I)):
        if all(sum(x[j] for x in P) == M[f]*(f-1)
               for j, f in enumerate(M)):
            yield P


@lru_cache(None)
def vectors(A, s, t):
    """Nonnegative v with coordinate sum s and scalar product t against A."""
    if not A:
        return [()] if not s and not t else []
    if s*A[0] > t or s*A[-1] < t:
        return []
    return [(v,)+w for v in range(s+1)
            for w in vectors(A[1:], s-v, t-v*A[0])]


def tensors(A, M, C, P):
    """First choose all squares. Then fix the remaining products."""
    r = sum(A)
    h = r*(r+4)//49
    trace = tuple(a+sum(c[i] for c in C) for i, a in enumerate(A))

    def choices(i, j):
        s = (A[i]+A[j])//2
        t = (A[i]*A[j]+h)//2 - 2*(i == j)
        for v in vectors(A, s, t):
            for k, m in enumerate(M.values()):
                u = dot(C[k], v) + m*(i == j)
                if i == j and u != P[i][k]:
                    break
                x, y = C[k][i], C[k][j]
                if (m*u-x*y)**2 > (m*P[i][k]-x*x)*(m*P[j][k]-y*y):
                    break
            else:
                yield v

    choices_by_pair = {p: list(choices(*p)) for p in pairs}
    if not all(choices_by_pair.values()):
        return
    by_key = {}
    for i, j in combinations(I, 2):
        index = by_key[i, j] = {}
        for v in choices_by_pair[i, j]:
            index.setdefault((v[i], v[j], dot(v, v)), []).append(v)

    def compatible(i, j, x, y):
        if i > j:
            return compatible(j, i, y, x)
        return by_key[i, j].get((x[j], y[i], 1+dot(x, y)), [])

    diagonal = {}

    def fill(available, left):
        if not available:
            if not any(left):
                W = {(i, j): compatible(i, j, diagonal[i], diagonal[j])
                     for i, j in combinations(I, 2)}
                yield from complete(diagonal, W)
            return
        i = min(available, key=lambda a: len(available[a]))
        for v in available[i]:
            s = tuple(a-b for a, b in zip(left, v))
            if min(s) < 0:
                continue
            new = {j: [w for w in ws if compatible(i, j, v, w)]
                   for j, ws in available.items() if j != i}
            if not all(new.values()):
                continue
            if any(not (sum(min(w[k] for w in ws) for ws in new.values())
                        <= s[k] <=
                        sum(max(w[k] for w in ws) for ws in new.values()))
                   for k in I):
                continue
            diagonal[i] = v
            yield from fill(new, s)
            del diagonal[i]

    yield from fill({i: choices_by_pair[i, i] for i in I}, trace)


def complete(diagonal, off):
    table = {(i, i): diagonal[i] for i in I}

    def pairing(i, j, k, l):
        return dot(table[i, j], table[k, l]) + (i == j and k == l)

    def coherent(i, j, k, l):
        try:
            return pairing(i, j, k, l) == pairing(i, k, j, l)
        except KeyError:  # at least one of the four products is still missing
            return True

    def fill(W):
        if not W:
            assert all(coherent(*x) for x in product(I, repeat=4))
            assert all(table[i, j][k] == table[i, k][j]
                       for i, j, k in product(I, repeat=3))
            yield dict(table)
            return
        i, j = min(W, key=lambda p: len(W[p]))
        for v in W[i, j]:
            table[i, j] = table[j, i] = v
            if all(coherent(i, j, k, l) and coherent(i, j, l, k) for k, l in pairs):
                new = {}
                for (a, b), ws in W.items():
                    if (a, b) == (i, j):
                        continue
                    if a in (i, j):
                        ws = [w for w in ws if w[i+j-a] == v[b]]
                    elif b in (i, j):
                        ws = [w for w in ws if w[i+j-b] == v[a]]
                    if not ws:
                        break
                    new[a, b] = ws
                else:
                    yield from fill(new)
            del table[i, j], table[j, i]

    yield from fill(off)


def canonical(A, t):
    return min(tuple(t[p[i], p[j]][p[k]] for i, j, k in multisets(I, 3))
               for p in permutations(I) if all(A[i] == A[p[i]] for i in I))


def run():
    data = list(spectra())
    print("One irrational pair, divisor spectra", len(data),
          "parameters", sorted({r for r, _ in data}))
    active = {r: profiles(r) for r, _ in sorted(data) if profiles(r)}
    print("Trace profiles", active)
    found = {r: set() for r in active}
    for r, codes in data:
        for A in profiles(r):
            if 3 in codes:
                # Three is inert in Q(sqrt(5)) at this parameter.
                assert r == 45
                continue
            M = Counter(codes)
            solutions = [canonical(A, t) for C in sums(A, M)
                         for P in squares(A, M, C) for t in tensors(A, M, C, P)]
            print("Parameter", r, "codes", codes, "first trace", A[0],
                  "labelings after ordering sums", len(solutions),
                  "classes", len(set(solutions)))
            found[r].update((A, u) for u in solutions)
    counts = {r: len(S) for r, S in found.items()}
    print("One-pair upper bounds", counts)
    assert counts == {45: 2, 49: 1}


if __name__ == "__main__":
    run()
