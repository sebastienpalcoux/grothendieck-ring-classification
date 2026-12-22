"""A dyadic character test for the order at conductor 140."""
from functools import lru_cache
from itertools import product

from oct140base import (ONE, ZERO, Z, J, add, dot, fmul, gal, generators, inverse,
                        mod, mul, power, reduceq, scale, squareclasses)


P = ((8, 6, -4, 6), (10, 6, -6, 6), (11, 5, -5, 5))


def hsign(gens, c):
    q = 128
    G = [reduceq(a, q) for a in gens]
    H = [power(x, 15, q) for x in G]
    y = ONE
    for u, i in zip(H, c):
        if i:
            y = mul(y, u, q)

    def ratio(x):
        return mul(gal(x, 5), inverse(x, q), q)

    V = {ONE}
    for i in [2]+list(range(4, 11)):
        x = ratio(mul(H[i], H[i], q))
        while x not in V:
            V |= {mul(v, x, q) for v in V}
            x = mul(x, x, q)
    assert len(V) == 32768
    z = ratio(y)
    count = 0
    for x in V:
        w = mul(z, x, q)
        if any(mod(add(w, ONE), 8)):
            continue
        a = tuple(t//2 for t in add(ONE, w))
        b = tuple(t//2 for t in add(ONE, w, -1))
        R = mul(mul(Z, a, 64), inverse(b, 64), 64)
        assert not any(R[4:]) and dot(R[:4], (1, -7, 1, -7)) % 64 == 32
        count += 1
    assert count == 4096
    print('Signs modulo 128, retained', len(V), count)


@lru_cache(None)
def bits(t, s):
    # The bit at i records whether the ith odd triple satisfies this equation.
    return sum(1 << i for i, x in enumerate(product(range(1, 16, 2), repeat=3))
               if (dot(x, t)-s) % 16 == 0)


def check(k, d, v, r):
    t = 1 << (k-4)
    q = 1 << k
    a = P[r]
    bv = scale(d, t)+v
    ib = inverse(bv, q)
    b = (1 << 512)-1
    for g in (1, 2, 4, 5, 3, 6, 7):
        U = mul(ib, gal(bv, g), q)
        z = U[:4]
        assert all(x % t == 0 for x in U[4:])
        w = tuple(x//t for x in U[4:])
        for j in J:
            s = (a[0]*z[j]+a[1]*(z[j-1]+z[(j+1)%4])+a[2]*z[j-2]) % 16
            b &= bits((w[j], (w[j-1]+w[(j+1)%4]) % 16, w[j-2]), s)
            if not b:
                return False
    if r==2:
        for i, x in enumerate(product(range(1, 16, 2), repeat=3)):
            if b>>i&1:
                assert (x[0]-x[2])%8==4
    return True


def residue(k):
    t = 1 << (k-4)
    for x in product(range(3, 16, 4), range(1, 16, 4), range(3, 16, 4)):
        v = (1, *x)
        if sum(v) % 8 != 4:
            continue
        iv = inverse(v+ZERO[:4], 16)[:4]
        ps = [dot(fmul(iv, tuple(int(i == j) for i in J)), (1, -7, 1, -7))
              for j in J]
        for p in range(1+int(k > 5)):
            for l in product(range(p, 16, 2), repeat=3):
                d = l+(-sum(l) % 16,)
                h = dot(d, (1, -1, 1, -1)) % 16 == 8
                w = all((d[j]+d[j-1]) % 16 == 0 for j in J)
                if not h and not w:
                    continue
                if (t*dot(d, ps)-32) % min(16*t, 64):
                    continue
                yield d, v, h, w


def run():
    hsign(generators(), squareclasses()[4])
    expected = {5: [2048, 128, 256, 1024, 128, 0],
                6: [2048, 0, 128, 1024, 0, 128],
                7: [4096, 0, 0, 0, 0, 0]}
    for k in expected:
        counts = [0]*6
        for d, v, h, w in residue(k):
            for r, ok in enumerate((h, h and w, w)):
                if not ok:
                    continue
                counts[r] += 1
                if check(k, d, v, r):
                    assert d[0] % 2 == int(r == 2)
                    counts[3+r] += 1
        print('k', k, 'before and after the odd triple', *counts)
        assert counts == expected[k]


if __name__ == '__main__':
    run()
