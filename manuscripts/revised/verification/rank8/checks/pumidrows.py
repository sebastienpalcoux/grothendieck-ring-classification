"""Splitting traces into individual static characters, then testing triples."""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import combinations, combinations_with_replacement as reps, permutations, product
from math import prod

from pufinite import products, rows
from pumidfinite import directions
from puquadratic import sf
from pustatic import extend, fundamental_signed, odd_test, pair, primes
from thirteenrows import candidates, coefficients, data, I


@cache
def small_orbits(f, m):
    ds = [d for d in range(-f, f+1) if abs(d) >= 3 and fundamental_signed(d)
          and 2*f % d == 0 and (d > 0 or f % d == 0)]
    return [(1,)*(m-2*i)+h for i in range(1+m//2) for h in reps(ds, i)]


def choices(r, F, nu):
    f, c, n, T, L, U, A, B, k = r
    for h in product(*(small_orbits(g, m) for g, m, x in F)):
        w = tuple((g, d) for (g, m, x), H in zip(F, h) for d in H)
        if sum(d < 0 for g, d in w) != nu.count(0)//2:
            continue
        if f.count(5) == 2 and (5, 5) in w:
            continue
        if sf(c*B*prod(f)*prod(abs(d) for g, d in w)) != 1:
            continue
        if sf(prod(g//-d for g, d in w if d < 0)) != 1:
            continue
        if all(odd_test(c, w, p) for p in primes(L) if p > 2):
            yield h


def splitrows(r, d, F, nu, h):
    W0 = directions(d)+tuple(x for g, m, x in F)

    def rec(W, pending, pieces):
        if not pending:
            yield pieces
            return
        (f, m, x), D = pending[0]
        t = D[0]
        b = 2 if t != 1 and t % 2 else 1
        a = 1+(t != 1 and not t % 2)
        # x is the remaining trace, a*z the trace of the new orbit.
        # The omitted equation for y is redundant by the unit column.
        pre = W[:2]+W[3:]
        YY = extend(pre, 0, 2*f//abs(t), (nu, x)) if t != 1 else [None]
        for y in YY:
            if t != 1:
                assert not pair(x, y)
                if t < 0 and any(i and v for i, v in zip(y, nu)):
                    continue
                if f % 2 and pair(y, nu):
                    continue
            R = pre if t == 1 else pre+(y,)
            if len(D) == 1:
                if any(i % a for i in x):
                    continue
                ZZ = (tuple(i//a for i in x),)
            else:
                ZZ = extend(R, b, f*b*b//(1+(t != 1)), (nu, x))
            for z in ZZ:
                if b == 2 and any((i-j) % 2 for i, j in zip(z, y)):
                    continue
                if f % 2 and pair(z, nu) != b:
                    continue
                if pair(z, x)*a != (1+(t != 1))*f:
                    continue
                new = pieces+(((f, t), (z, y) if t != 1 else (z,)),)
                if len(D) == 1:
                    yield from rec(R+(z,), pending[1:], new)
                else:
                    u = tuple(v-a*w for v, w in zip(x, z))
                    pend = (((f, m-1-(t != 1), u), D[1:]),)+pending[1:]
                    yield from rec(R[:2]+(u,)+R[2:]+(z,), pend, new)
    yield from rec(W0, tuple(zip(F, h)), ())


def small_fields(S):
    count = Counter()
    kept = []
    for r, d, F, nu in S:
        for h in choices(r, F, nu):
            count[0] += 1
            for y in splitrows(r, d, F, nu, h):
                count[1] += 1
                w, H = zip(*y)
                v = sum(H, ())
                assert all(not pair(x, z) for i, x in enumerate(v) for z in v[:i])
                if products(r, d, w, H):
                    kept.append((r, d, nu, w, H))
    print("  quadratic or smaller: field choices, frames, products",
          count[0], count[1], len(kept))
    print("  products by lengths", sorted(Counter(z[0][0] for z in kept).items()))
    return kept


def dimensions(d):
    assert all(a % 2 == b % 2 == 0 for v, x, a, b in d)
    return ((1, 0),)+tuple((a//2, b//2) for v, x, a, b in d)


def cubic(S):
    for r, d, F, nu in S:
        if r[0].count(9) < 3:
            continue
        assert r[1] == 13 and all(nu)
        if r[0].count(9) == 3:
            assert r[0] == (6, 6, 9, 9, 9, 18)
            continue  # three unramified axes of valuation one at two
        assert r[0] == (4, 9, 9, 9, 9, 36)
        A, total, B = (z for f, m, z in F)
        W = directions(d)+(A, total, B)
        for x in rows(d, 3, 1):
            if not all(pair(x, z) == (9 if g == 9 else 0) for g, m, z in F):
                continue
            if pair(x, nu) != 1:
                continue
            h = tuple(i-3*j for i, j in zip(total, x))
            assert pair(h, h) == 9
            for J in combinations(range(1, 8), 3):
                if any(len({y[i] for i in J}) > 1 for y in W+(x, nu)):
                    continue
                for s in (-1, 1):
                    for i, j, k in (J, (J[0], J[2], J[1])):
                        y, z = (tuple(s*((l == p)-(l == k)) for l in I) for p in (i, j))
                        N = coefficients(dimensions(d), A, B, h, x, y, z, True)
                        if N is not None:
                            yield d, nu, N


@cache
def targets():
    return dict(candidates())


def identify(d, nu, N, cubic):
    dim = dimensions(d)
    first = dim[1][0] == 3
    assert dim == data(first)[0]
    assert nu == tuple(1-2*(i == (4 if first else 5)) for i in I)
    key = ('thirteen16' if first else 'thirteen10')+('C' if cubic else 'R')
    T = targets()[key]
    J = data(first)[-1]
    for order in permutations(J):
        v = list(I)
        for i, j in zip(J, order):
            v[i] = j
        if all(N[i][j][k] == T[v[i]][v[j]][v[k]] for i, j, k in reps(I, 3)):
            return key
    raise AssertionError('unidentified table')


def finish(S):
    high = sorted({(r[1], f, m, nu.count(0)) for r, d, F, nu in S for f, m, x in F if m >= 3})
    print("  multiplicities at least three: c, length, multiplicity, zeros", high)
    assert high == [(13, 9, 3, 0), (13, 9, 4, 0), (13, 12, 3, 0),
                    (13, 12, 3, 2), (17, 8, 6, 0), (17, 8, 6, 2)]
    kept = small_fields(S)
    seen = Counter()
    surviving24 = []
    for r, d, nu, w, H in kept:
        f, c, n, T, L, U, A, B, k = r
        if c == 13:
            assert f == (4, 9, 9, 9, 9, 36) and n == 3 and all(t == 1 for g, t in w)
            a, x, y, z, h, b = (t[0] for t in H)
            N = coefficients(dimensions(d), a, b, h, x, y, z, False)
            seen[identify(d, nu, N, False)] += 1
            continue
        assert c == 24 and n == 4 and f.count(5) == 2
        if f[0] == 4:
            assert pair(H[0][0], nu) == 2 and sum(g % 5 == 0 for g in f) == 2
            continue
        assert f == (5, 5, 8, 8, 12, 16)
        if (8, 8) in w:
            assert pair(H[w.index((8, 8))][1], nu)
            continue
        assert (8, -8) in w
        assert dimensions(d)[1:] == ((10, 2), (18, 4), (25, 5), (25, 5),
                                     (40, 8), (49, 10), (78, 16))
        surviving24.append((n, w))
    for d, nu, N in cubic(S):
        seen[identify(d, nu, N, True)] += 1
    print("  discriminant thirteen, records", sorted(seen.items()))
    print("  remaining at twenty-four", len(surviving24), sorted(set(surviving24)))
