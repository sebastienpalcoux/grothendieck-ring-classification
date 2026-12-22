"""Finite version of the argument with the local Weyl coefficient at two."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import lcm, prod

from puhigh import up
from pumidrows import small_orbits
from puquadratic import sf
from silvercolumns import blocks, vals, columns, splitrows
from silverpower import complete
from threefixed import dot, refine, single, static_data, v2

N = 10**8
EPS = Q(801, 10**6)
ENERGY = Q(8, N)


def lengths(a=(), x=Q(1), u=Q(500001, 10**6)):
    if len(a) == 3:
        cap = min(20999, 1//(x-u)) if x > u else 20999
        for v in range(a[-1], cap+1):
            yield a+(v,), x-Q(1, v)
        return
    for f in range(a[-1] if a else 4, 21000):
        if x-Q(4-len(a), f) > u:
            break
        if f == 5 or a and f == 4:
            continue
        if f == 6 and a.count(6) and (a.count(6) >= 2 or 4 in a):
            continue
        yield from lengths(a+(f,), x-Q(1, f), u)


def fields(f):
    if f.count(6) >= 2 and f != (6, 6, 12, 12):
        return
    if f.count(6) == 1 and sum(i % 3 == 0 for i in f) < 2:
        return
    if len(set(f)) == 4 and sf(prod(f)) not in (1, 2):
        return
    # A possible cubic orbit can be counted as three singletons here.
    # At four eights the length tuple is kept in any event.
    for z in product(*((small_orbits(g, f.count(g)) if f.count(g) > 1 else [(1,)])
                       for g in sorted(set(f)))):
        w = tuple((g, d) for g, H in zip(sorted(set(f)), z) for d in H)
        if sf(prod(g//-d for g, d in w if d < 0)) != 1:
            continue
        d = sf(prod(f)*prod(abs(d) for g, d in w))
        if d not in (1, 2):
            continue
        if all(d == 1 for g, d in w) and max(map(f.count, f)) < 3:
            if any(g % p == 0 and g % (p*p) and not any((g+h) % (p*p) == 0 for h in f)
                   for p in (3, 5) for g in f):
                continue
        yield w


def test(f, x, b):
    z = [a/g for a, g in zip(b, f)]
    q = 1-sum(z)
    return (2*x+abs(q) <= 1+EPS and q*q/2+2*dot(z, z) <= 1
            and q*q/x+dot(z, b) <= 8)


def coarse():
    for f, x in lengths():
        G = list(fields(f))
        if not G:
            continue
        if f[3] == f[2]:
            for b in static_data(f):
                if test(f, x, b):
                    yield f, x, b, G
            continue
        r = f[-1]
        Y = 1+EPS-2*x
        for b0 in static_data(f[:3]):
            z = [a/j for a, j in zip(b0, f)]
            if 2*dot(z, z) > 1 or dot(z, b0) > 8:
                continue
            q = 1-sum(z)
            if max(0, abs(q)-Y)**2*r > 8-dot(z, b0):
                continue
            for j in single(r):
                if abs(q*r-j) > r*Y:
                    continue
                b = b0+(Q(j),)
                if test(f, x, b):
                    yield f, x, b, G


def opposite(f, x, b):
    z = [i/j for i, j in zip(b, f)]
    for g in set(f[1:]):
        if g % 4:
            continue
        s = Q(1, 4)+Q(1, g)
        w = x-s
        if w <= 0 or s*s+w*w > Q(1, 8)+ENERGY or s.denominator % 2:
            continue
        assert f.count(g) == 1
        i = f.index(g)
        if (4+g-2*(2-b[i])) % 8:
            continue
        d = z[i]-Q(1, 2)
        e = 1-sum(z)-d
        if d*d+e*e+2*dot(z, z) > 1 or d*d/s+e*e/w+dot(z, b) > 8:
            continue
        if any((2*s+k*d)**2+(2*w+k*e)**2 > Q(1, 2)+EPS for k in (-1, 1)):
            continue
        yield f, tuple(map(int, b)), g


def saturated(f, x, b):
    z = [i/j for i, j in zip(b, f)]
    s = sum(2*t/g for t, g in zip(z, f))
    w = x-s
    if min(s, w) <= 0 or s*s+w*w > Q(1, 8)+ENERGY:
        return
    if lcm(*(Q(2*t, g).denominator for t, g in zip(z, f))) % w.denominator:
        return
    if v2(s.denominator) < max(1, v2(w.denominator), max(map(v2, f))-1):
        return
    assert all(t.denominator == 1 for t in b)
    yield f, tuple(map(int, b)), s, w


def equality_rows(f, x, means):
    # Equality after separating rational rows leaves no variance within
    # any orbit. All evaluations are then integers, even at even lengths.
    # Use the same total on each length as in the coarse projection.
    if len(set(f)) == len(f):
        if 2*sum((v/g)**2 for v, g in zip(means, f)) == 1:
            yield from saturated(f, x, means)
        return
    choices = [single(g) if f.count(g) > 1 else (a,) for g, a in zip(f, means)]
    for b in product(*choices):
        if any(f[i] == f[i+1] and b[i] > b[i+1] for i in range(3)):
            continue
        if any(sum(a for g, a in zip(f, b) if g == h) != f.count(h)*v
               for h, v in zip(f, means)):
            continue
        z = [Q(a, g) for a, g in zip(b, f)]
        if sum(z) == 1 and 2*dot(z, z) == 1 and dot(z, b) <= 8:
            yield from saturated(f, x, tuple(map(Q, b)))


def zero(f, x, b, G):
    for w in G:
        F = next(((g, j) for g, j in w if j != 1), None)
        if f[1] == 6 and F:
            assert f in ((4, 6, 12, 12), (4, 6, 18, 18))
            continue
        for hs, B, pair, disc in splitrows(f[1:], F, b[1:]):
            if f[1] == 6 and not any(g % 9 == 3 and (B[1]-u) % 3 == 0 for g, u in zip(f, B)):
                continue
            if F and F[0] == 8 and B[pair[0]] % 2:
                continue
            for t in blocks(f, B, pair, disc):
                for V, W in vals(f, pair, disc, t):
                    for U, Y in columns(f, pair, t, V, W, finite=True):
                        if refine(8, f[1], f[2], pair, B, t, U, Y,
                                  last=f[3], loss=EPS, energy=ENERGY):
                            yield f, B, pair, disc, t, V, W, U, Y


def run():
    seen = set()
    pos, sat, nofour = [], [], set()
    total = 0
    for f, x, b, G in coarse():
        total += 1
        assert Q(9, 28) <= x <= Q(1, 2)
        if x == Q(1, 2):
            continue
        if f[0] != 4:
            assert all(t.denominator == 1 for t in b)
            nofour.add((f, tuple(map(int, b))))
        elif b[0]:
            pos.extend(opposite(f, x, b))
        else:
            sat.extend(equality_rows(f, x, b))
            if 2*sum((v/g)**2 for v, g in zip(b, f)) < 1:
                seen.update(zero(f, x, b, G))
    print("Two large pairs at discriminant eight, coarse records", total)
    print("  without four", sorted(nofour))
    print("  opposite signs", sorted(pos))
    print("  sum equality", sorted(sat))
    print("  columns before extension", sorted(Counter(r[0] for r in seen).items()))
    out = Counter()
    for r in seen:
        f, b, pair, disc, t, V, W, U, Y = r
        if f == (4, 10, 10, 10):
            assert disc == 5
            continue
        if pair and 12 in f:
            assert disc == 8 and t[2] == t[2+pair[0]]
            continue
        for cols in complete(r, finite=True):
            x = 1-sum(Q(1, g) for g in f)
            assert 2*x == sum(Q(v, g) for v, g in zip(b, f))
            assert V <= 10 and V < 4*max(map(v2, f))
            out[f, b, V] += 1
    print("  after extension", sorted(out.items()))


if __name__ == "__main__":
    run()
