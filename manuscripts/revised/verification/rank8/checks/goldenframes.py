"""Four static lengths in the golden field, last one at least 10^6.
Determine the possible five-row orthogonal frames, with no cutoff on D.
"""
from bisect import bisect_left
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import combinations, product
from math import lcm, prod

from golden import choices, data, LIMITS, mul, pairs, root, unit
from goldenhead import K, split_fail, static_filter
from goldenlast import inert, lattice, splits, v2
from goldenprefix import ratios
from pumidrows import small_orbits
from puquadratic import sf
from pustatic import extend, frame, pair, usable, valuation
from threefixed import partitions, static_data

U0 = Q(1, K)
E0 = Q(7, 1000)
E1 = Q(3, 1000)


DEFAULT = (K, 4000, E0, E1, 40, Q(688, 1000))


def supplement(settings=DEFAULT):
    """List H and its indicator, retaining upper bounds for 4x+q and x."""
    K, N, E0, E1, B0, end = settings
    U0 = Q(1, K)
    assert Q(4, B0)+root(Q(8, B0))+root(Q(9, 5))+E0 < Q(19, 10)
    assert 12*U0+root(40*U0) < E0 and 2*U0+root(8*U0)+Q(1, 10**12) < E1
    for z in pairs(N):
        w, a, _ = data(z)
        m, l = z
        if w < Q(1, B0) or 5*max(0, Q(7, 20)-w-U0)**2+a*a > 1+20*U0**2:
            continue
        for t, e, r, inv in choices(z):
            if t*t > 1 or r > 8 or any(abs(i*a+e) > C for i, C in LIMITS):
                continue
            h = (9-(4*a+e)**2)/5
            if z == (1, 3):
                h = min(h, Q(4, 5))
            B = root(h)+4*w+t+E0
            if B < Q(19, 10):
                continue
            c = root(3*(1-t*t)/2)
            xmax = min(w+root((1-a*a)/5+4*U0**2)+U0, (B-1+c)/4)
            if xmax <= w:
                continue
            split = bool(m % 3 and not l % 2)
            if split:
                xmax = min(xmax, (B+E1)/5)
                lower = max(w, Q(7, 20), 1-c-E1)
                if all(not lower-E1 <= (w+t+sign*(e+a)*root(Q(1, 5)))/2 <= xmax+E1
                       for sign in (-1, 1)):
                    continue
            assert xmax < end
            yield B, z, w, a, t, e, r, inv, xmax, split


def windows(H, E0=E0, E1=E1):
    """Store the possible pairs (floor(100x),floor(40q)) for each supplement."""
    cells = defaultdict(list)
    for j, (B, z, w, a, t, e, r, inv, xmax, split) in enumerate(H):
        E = root((1-e*e)/5)
        c = root(3*(1-t*t)/2)
        for v in range(max(35, int(w*100)), 1+int(xmax*100)):
            x = Q(v, 100)
            q0 = max(t-E-E0, 1-c, x-E1 if split else -1)
            q1 = min(t+E+E0, B-4*x, x+Q(1, 100)+E1 if split else 2)
            for u in range(q0*40//1, q1*40//1+1):
                cells[v, u].append(j)
    return cells


@cache
def partial(f):
    out = []
    for b in static_data(f):
        U = 2*sum((r/g)**2 for g, r in zip(f, b))
        m = sum(r*r/g for g, r in zip(f, b))
        if U > 1 or m > 8 or f[0] == 4 and 5 in f and b[0]:
            continue
        out.append((b, U, m, sum(r/g for r, g in zip(b, f))))
    return out


def prefixes(H, settings=DEFAULT):
    K, N, E0, E1, B0, end = settings
    U0 = Q(1, K)
    Y = windows(H, E0, E1)
    X = {v: (Q(min(j for i, j in Y if i == v), 40), Q(1+max(j for i, j in Y if i == v), 40))
         for v in {t[0] for t in Y}}

    def rec(f=(), x=Q(1)):
        if len(f) < 3:
            for g in range(f[-1] if f else 4, 400):
                if x-Q(3-len(f), g) > end:
                    break
                if g == 4 and f or g == 5 and f.count(5) == 2 or g % 25 == 0 and 5 in f:
                    continue
                yield from rec(f+(g,), x-Q(1, g))
            return
        v = int(x*100)
        if v not in X or f.count(6) >= 2:
            return
        if f[1] == f[2]:
            options = partial(f)
        else:
            if len(set(f)) == 3 and sum(g % 4 == 2 for g in f) == 1:
                g = next(g for g in f if g % 4 == 2)
                if Q(1, g) > root(8*U0)+U0:
                    return
            options = ((b+c, p+r, m+l, q+u) for b, p, m, q in partial(f[:2])
                       for c, r, l, u in partial((f[2],))
                       if p+r <= 1 and m+l <= 8 and X[v][0] <= 1-q-u <= X[v][1])
        for b, U, m, q0 in options:
            M, q = 8-m, 1-q0
            key = (v, q*40//1)
            if key not in Y or q*q > x*M or max(0, abs(q)-root(M*U0))**2 > 2*(1-U):
                continue
            if not static_filter(f, b, K):
                continue
            assert 4*x+q > Q(19, 10)
            yield f, x, b, q, U, M, Y[key]
    yield from rec()


def scalars(settings=DEFAULT):
    U0 = Q(1, settings[0])
    H = list(supplement(settings))
    for f, x, b, q, U, M, indices in prefixes(H, settings):
        for j in indices:
            B, z, w, a, t, e, r, inv, xmax, split = H[j]
            if 4*x+q > B or x > xmax:
                continue
            m, l = z
            if 5 in f and m % 2 and (not l % 5 or not l % 3 or not l % 7):
                continue
            y, d = x-w, q-t
            if y <= 0 or r > M or t*t+U > 1:
                continue
            if 5*max(0, y-U0)**2+a*a > 1+20*U0**2 or d*d > y*(M-r):
                continue
            if max(0, abs(d)-root((M-r)*U0))**2+t*t+U > 1:
                continue
            p = min(U0, 2*U0**2/(y-U0)) if y > U0 else U0
            if any(abs(i*y+d) > root((C*C-(i*a+e)**2)/5)+i*(U0+2*p)+root((M-r)*(U0+4*p))
                   for i, C in LIMITS):
                continue
            if 5 in f:
                low = Q(4472135954, 10**9)*max(0, y-U0-2*p)-Q(1, 10**9)
                high = Q(4472135956, 10**9)*y+Q(1, 10**9)
                v = ratios()
                h = bisect_left(v, low)
                if h == len(v) or v[h] > high:
                    continue
            if split and (abs(q-x) > root(8*U0)+U0 or split_fail(w, a, t, e, y, U0+p+root(8*p))):
                continue
            yield f, x, b, q, z, w, a, t, e, r, inv


def fields(rec):
    """The character fields at the three short lengths, parity and square class."""
    f, x, b, q, (m, a), w, alpha, t, e, r, inv = rec
    assert m % 3 == 0 or a % 2
    assert len(set(f)) > 1 or f == (8, 8, 8)
    if f[0] == 4 and b[0] == 2:
        assert lcm(*f, a, 2) < K//2 and x-w < Q(1, 2) and 2*(x-w)+q-t+E1 < 1
    for j in (0, 1):
        if not a % 5 and m % 2 and not j:
            assert w.denominator % 5 == 0
            continue
        if any(not a % p and m % 2 != j for p in (3, 7)):
            continue
        if j and any(any(g % p == 0 for g in f) and a % p for p in (3, 7)):
            continue
        for h in product(*(small_orbits(g, f.count(g)) for g in sorted(set(f)))):
            W = tuple((g, d) for g, h0 in zip(sorted(set(f)), h) for d in h0)
            if sf(prod(g//-d for g, d in W if d < 0)) != 1:
                continue
            C = sf(prod(f)*prod(abs(d) for g, d in W)*5**(j+m % 2))
            if j and any(C % p == 0 and a % p for p in (3, 7)):
                continue
            for p in sorted(set(p for g in f for p in inert(g))):
                if any(g % p == 0 and d != 1 for g, d in W):
                    continue
                E = [g for g in f if valuation(g, p) == 1]
                if len(E) % 2:
                    if C % p or not any((g+C*i*i) % (p*p) == 0 for i in range(1, p) for g in E):
                        break
                elif len(E) == 2 and sum(E) % (p*p):
                    break
            else:
                assert all(g % 2 or d == 1 or d % 4 == 0 or d % 8 == 5 for g, d in W)
                yield j, W, C


@cache
def groups(n):
    return tuple(partitions(n, -1))


def blocks(rec, W, C):
    """Try partitions of orbits into unions of dyadic blocks under Frobenius."""
    f, x, b, q, (m, a), w, alpha, t, e, r, inv = rec
    u, A = v2((x-w).denominator), v2(a)
    high = max(A, *map(v2, f), u)
    Y = tuple(i for i, (g, d) in enumerate(W) if not g % 2)
    for B in splits(f, W, b):
        if any(g % 4 == 0 and d % 4 == 0 and z % 4 for (g, d), z in zip(W, B)):
            continue
        if t*t+2*sum(Q(z*z, (1+(d != 1))*g*g) for z, (g, d) in zip(B, W)) > 1:
            continue
        if r+sum(Q(z*z, (1+(d != 1))*g) for z, (g, d) in zip(B, W)) > 8:
            continue
        for H in groups(len(Y)+3):
            D, E, Z = H[:3]  # the two moving pairs and the final length
            G = [H[3+Y.index(i)] if i in Y else -i-1 for i in range(len(W))]
            if f[0] == 4 and b[0] == 2 and G[0] != D:
                continue
            if not A and H.count(E) > 1:
                continue
            if any(d == 1 and H.count(G[i]) == 1 for i, (g, d) in enumerate(W) if i in Y):
                continue
            if any(d == 1 and g % 4 == 2 and (H.count(G[i]) != 2 or G[i] in (D, E))
                   for i, (g, d) in enumerate(W)):
                continue
            if any(G[i] == G[h] and ((d == z == 1 and (g+y-2*(B[i]-B[h])) % 8)
                                     or (g == 4 and y == 8 and abs(z) == 8))
                   for (i, (g, d)), (h, (y, z)) in combinations(enumerate(W), 2)):
                continue
            for l in set(H):
                M = sum((Q(1+(d != 1), g) for o, (g, d) in zip(G, W) if o == l), w if l == E else Q(0))
                T = sum((Q(b0-1-(d != 1), g) for o, (g, d), b0 in zip(G, W, B) if o == l),
                        t-w if l == E else Q(0))
                v = sum((1+(d != 1))*v2(g)-v2(d) for o, (g, d) in zip(G, W) if o == l)
                if (v+(l == Z and C % 2 == 0)) % 2:
                    break
                if l != D and l != Z and (T or v2(M.denominator)):
                    break
                if l == Z:
                    last = M, T
            else:
                M, T = last
                for vk in range(v2(C), high+3, 2):
                    if (vk == 0) != (H.count(Z) == 1):
                        continue
                    if vk == 1 and (Z in (D, E) or H.count(Z) != 2):
                        continue
                    if any(d == 1 and G[i] == Z and min(2, vk) != min(2, v2(g)) for i, (g, d) in enumerate(W)):
                        continue
                    if Z != D and vk and (not T or abs(T) > E1 or v2(M.denominator) != vk or v2(T.denominator) != vk):
                        continue
                    for V in (range(1, u+1) if vk == u and u else [1+max(vk, u)]):
                        if V < max(vk, high):
                            continue
                        if f[0] == 4 and b[0] == 2 and V >= 3 and V == max(vk, high):
                            continue
                        yield B, tuple([D, E]+G+[Z]), V, vk


@cache
def fill(W, z):
    """Fill the H-pair and compute all possible indicator evaluations."""
    m, a = z
    l, r = (a, a) if m % 2 else (2*a, 2*a//5)
    x0, y0 = unit(-(m//2))
    out = set()
    for F in frame(W):
        if not usable(F):
            continue
        rows, j, S = [], 0, set()
        for g, d in W:
            h = 2 if d != 1 and not d % 4 else 1
            rows.append(tuple(x*h for x in F[j]))
            if d < 0:
                S.update(i for i, k in enumerate(F[j+1]) if k)
            j += 1+(d != 1)
        if S and len(S) != 2:
            continue
        for y in extend(F, y0, r):
            for x in extend(F+(y,), x0 if m % 2 else 2*x0+y0, l):
                if m % 2 == 0 and any((b+c) % 2 for b, c in zip(x, y)):
                    continue
                G = F+(x, y)
                if not usable(G):
                    continue
                h = x if m % 2 else tuple((v-w)//2 for v, w in zip(x, y))
                A, B = zip(*(mul((v, w), unit(m//2)) for v, w in zip(h, y)))
                L = F+(tuple(2*u+v for u, v in zip(A, B)), B)
                if not lattice(W+((0, 5),), L):
                    continue
                for u in product(*((0,) if i in S else (-1, 1) for i in range(1, 8))):
                    nu = (1,)+u
                    b = tuple(pair(nu, v) for v in rows)
                    val = (pair(nu, h), pair(nu, y))
                    out.add((G, L, b, val))
    return sorted(out)


def same_partition(W, L, z, G):
    keys = {}
    i = 0
    for (g, d), v in zip(W+((z[1], 5),), G[2:-1]+(G[1],)):
        k = 1+(d != 1)
        if not g % 2:
            if d % 2 and d != 1:
                assert d % 8 == 5
                row = tuple(((x-y)//2 % 2, y % 2) for x, y in zip(*L[i:i+2]))
                key = min(row, tuple(((x+y) % 2, y) for x, y in row))
            else:
                key = tuple(((x+(d//4)*y) % 2, 0) for x, y in zip(L[i], L[i if k == 1 else i+1]))
            if any((key == a) != (v == b) for a, b in keys.items()):
                return False
            keys[key] = v
        i += k
    return True


@cache
def frames():
    count = Counter()
    fives = Counter()
    out = set()
    for rec in scalars():
        count[0] += 1
        f, _, _, _, z, _, _, _, _, _, inv = rec
        m, a = z
        if 5 in f:
            fives[f, z] += 1
            continue
        if inv is None:
            inv = unit(2*m-m//2)
        for j, W, C in fields(rec):
            count[1] += 1
            for B, G, V, vk in sorted(set(blocks(rec, W, C))):
                count[2] += 1
                for F, L, v, y in fill(W, z):
                    if v != B or y != inv:
                        continue
                    count[3] += 1
                    if same_partition(W, L, z, G):
                        count[4] += 1
                        out.add((f, z, j, C, F))
    assert fives == {((4, 5, 5), (3, 8)): 5, ((4, 5, 5), (6, 120)): 1,
                     ((4, 5, 8), (6, 80)): 2, ((5, 5, 10), (6, 60)): 1}
    print("Golden field, three short lengths and H, records after successive tests",
          [count[i] for i in range(5)])
    print("  distinct orthogonal frames", len({z[-1] for z in out}))
    return sorted(out)


def run():
    frames()


if __name__ == "__main__":
    run()
