"""The four static positions at fundamental discriminant twelve."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations_with_replacement as reps, product
from math import prod

from pufinite import frames, rows
from puhigh import up
from pumidmove import powers, spectra, sizes, positions, sf
from pustatic import fundamental_signed, frame, extend, usable, pair
from threefixed import static_data

N = 25000000


def large_last():
    for f in reps(range(4, 14), 3):
        if f.count(4) > 1 or 5 in f:
            continue
        x = 1-Q(1, 1000)-sum(Q(1, v) for v in f)
        for m, t, _, _, B, M in powers(12)[:3]:
            step = 2 if m % 2 else 6
            for a in range(step, 41, step):
                w = Q(M, a)
                if (m, a) == (1, 2) or w*w*12*(t-2) > t+2:
                    continue
                if 12*(Q(999, 1000)*(x-w)**2+w*w*Q(t-2, t+2)) <= 1:
                    yield f, m, a


def short_rows(f):
    # H = 12 + 4 sqrt(3), with row r + b sqrt(3).
    for disc in ([1, -8, 8] if f == (4, 8, 8) else
                 [1, -7] if f == (4, 7, 7) else [1]):
        z = tuple((y, 1) for y in f) if disc == 1 else ((4, 1), (f[-1], disc))
        for F in frame(z):
            if not usable(F):
                continue
            for b in extend(F, 0, 2):
                for y in extend(F+(b,), 1, 4):
                    if usable(F+(b, y)):
                        yield disc, F, tuple(x+t for x, t in zip(y, b)), b


def signs(f, F, r, b):
    s = Q(3, 4)-sum(Q(1, y) for y in f)
    for e in product((-1, 1), repeat=7):
        nu = (1,)+e
        a = tuple(pair(row, nu) for row in F)
        if a[0] not in (0, 2) or any(x != 1 for x, y in zip(a, f) if y % 2):
            continue
        i, j = pair(r, nu), pair(b, nu)
        t, z = Q(i-j, 4), Q(i-3*j, 12)
        q = 1-sum(Q(x, y) for x, y in zip(a, f))-t
        if any(12*(3*(Q(1, 6)+h*z)**2 +
                   max(0, abs(2*s+h*q)-Q(3, 25))**2) > 4 for h in (-1, 1)):
            continue
        if 2*sum(Q(x, y)**2 for x, y in zip(a, f))+max(abs(q)-Q(1, 10), 0)**2+t*t > 1:
            continue
        sh = {}
        for x, y, row in zip(a, f, F):
            p = tuple(i % 2 for i in row)
            sh[p] = sh.get(p, 0)+Q(x-1, y)
        p = tuple((x+y) % 2 for x, y in zip(r, b))
        sh[p] = sh.get(p, 0)+t-Q(1, 4)
        yield sh


def lengths(a=(), x=Q(1)):
    if len(a) == 4:
        yield a, x
        return
    for g in range(a[-1] if a else 4, 1000):
        if x-Q(4-len(a), g) > Q(539, 1000):
            break
        if g == 5 or (g == 4 and a):
            continue
        yield from lengths(a+(g,), x-Q(1, g))


def determinant(f, B=6):
    if len(set(f)) == 1:
        return {1, B}
    repeated = sorted(set(i for i in f if f.count(i) > 1))
    E = [[1]+[d for d in range(-g, g+1) if abs(d) >= 3 and fundamental_signed(d)
              and 2*g % d == 0 and (d > 0 or g % d == 0)] for g in repeated]
    keep = set()
    for w in product(*E):
        if sf(prod(g//-d for g, d in zip(repeated, w) if d < 0)) != 1:
            continue
        z = sf(prod(f)*abs(prod(w)))
        if z in (1, B):
            keep.add(z)
    return keep


def large_h(f, x):
    if x > Q(408249, 10**6):
        return
    for b in static_data(f):
        z = [v/g for g, v in zip(f, b)]
        q = 1-sum(z)
        if q*q/2+2*sum(t*t for t in z) > 1 or q*q/x+sum(v*t for v, t in zip(b, z)) > 8:
            continue
        if 2*x+abs(q) <= Q(81810, 100000):
            yield b


def scales(x):
    R = Q(194**2, 194**2-4)
    for m, t, _, _, b, M in powers(12):
        if t > N+1:
            break
        r = Q(t+2, t-2)
        h = powers(12)[m][1]
        p = Q(h+2, h-2)
        if 12*x*x > r+p:
            break
        s0 = up(R/12)
        cap = min(N*M//t, max((194+M)//x, M//(x-s0)))
        if x > up(p/12):
            cap = min(cap, M//(x-up(p/12)))
        step = 2 if m % 2 else 6
        a0, b0 = x.numerator, x.denominator
        for a in range(step*max(2 if m == 1 else 1, 1+(M//x)//step), cap+1, step):
            if (12*(p.denominator*r.numerator*(a*a0-M*b0)**2
                    +r.denominator*p.numerator*(M*b0)**2)
                    <= p.numerator*r.numerator*(a*b0)**2):
                yield m, t, b, M, a


def unit_test():
    cnt = Counter()
    big, short = {}, []
    for f, x in lengths():
        if x < Q(7, 24):
            assert f in ((4, 6, 6, 6), (4, 6, 6, 7))
            continue
        ds = determinant(f)
        if not ds:
            continue
        cnt[0] += 1
        for b in large_h(f, x):
            big.setdefault(f, []).append(b)
        for data in scales(x):
            m, _, _, _, a = data
            cnt[1] += 1
            for n, T, L, U, A in spectra(12, f, x, data):
                if (1 if (n+m) % 2 == 0 else 6) not in ds:
                    continue
                cnt[2] += 1
                if 7 in f and f.count(7) == 2 and prod(f)//49 == 64:
                    assert f == (4, 7, 7, 16)
                    continue
                d = sizes(L, U, A, tuple(positions(12, T, L, U, A)))
                if d:
                    short.append((f, m, a, n, len(d)))
                    if f == (4, 6, 8, 8):
                        assert not any(any(frames(u, tuple((g, 1) for g in f))) for u in d)
    print("  large H", sorted(big))
    for f, records in big.items():
        for b in records:
            if f[1:3] == (6, 6) and b[1] == 1 and f[-1] in (16, 64, 100):
                assert b[0] == 2 or (f[-1], b[-1]) == (16, 10)
                assert f[-1] != 100
            if f == (4, 6, 8, 18):
                assert b[1] == b[3] == 0
            if f == (4, 6, 8, 12):
                assert b[0] == 2 or b[2] == 4
            if f == (4, 6, 8, 8):
                assert (b[0], b[1], 2*b[2]) in ((0, 0, 8), (0, 2, 6), (0, 4, 2),
                                                 (2, 0, 4), (2, 2, 2))
            if f == (4, 8, 8, 8):
                assert 3*b[1] == 8-2*b[0]
    print("  lengths, scales, spectra", [cnt[i] for i in range(3)])
    print("  dimension lists", short)


def supplement(d, F):
    for b in rows(d, 2, 0):
        if any(pair(b, t) for t in F):
            continue
        for r in rows(d, 6, 1):
            if pair(r, b) == 2 and all(not pair(r, t) for t in F):
                yield r, b


def coefficients(d, w, R, r, b):
    D = ((1, 0),)+tuple((t[2]//2, t[3]) for t in d)
    H = tuple(zip(r, b))

    def tri(z, i, j, k):
        a, h = z[i]
        x, y = z[j]
        p, q = z[k]
        u, v = a*x+3*h*y, a*y+h*x
        return u*p+3*v*q, u*q+v*p

    for i, j, k in reps(range(1, 8), 3):
        x, y = tri(D, i, j, k)
        v = Q(3*x-5*y, 12)
        x, y = tri(H, i, j, k)
        v += Q(x-y, 4)
        for (f, t), g in zip(w, R):
            a = g[0]
            x = a[i]*a[j]*a[k]
            if t == 1:
                v += Q(x, f)
            else:
                u = g[1]
                l = u[i]*u[j]*a[k]+u[i]*u[k]*a[j]+u[j]*u[k]*a[i]
                v += Q(2*(x+(t if t % 2 else t//4)*l), f*(8 if t % 2 else 1))
        yield v


def small():
    z = sizes(12, 3, 2, tuple(positions(12, 52, 12, 3, 2)))
    for w in [((4, 1), (12, 1), (12, -3)), ((4, 1), (12, 1), (12, 12)),
              ((6, 1), (6, 1), (12, 1), (12, 1))]:
        cnt = Counter()
        for d in z:
            for F in frames(d, w):
                cnt[0] += 1
                for r, b in supplement(d, sum(F, ())):
                    cnt[1] += 1
                    assert any(v < 0 or v.denominator != 1
                               for v in coefficients(d, w, F, r, b))
        print("  static orbits, static frames, full frames", w, cnt[0], cnt[1])


def run():
    print("Four static positions, discriminant twelve")
    print("  at large last", list(large_last()))
    for f in [(4, 6, 10), (4, 7, 7), (4, 7, 8), (4, 7, 9), (4, 8, 8)]:
        cnt = Counter()
        for g, F, r, b in short_rows(f):
            assert g == 1
            cnt[0] += 1
            for sh in signs(f, F, r, b):
                cnt[1] += 1
                assert sum(abs(z) > Q(1, 10) for z in sh.values()) > 1
        print("  prefix, short rows, signs", f, cnt[0], cnt[1])
    unit_test()
    small()


if __name__ == "__main__":
    run()
