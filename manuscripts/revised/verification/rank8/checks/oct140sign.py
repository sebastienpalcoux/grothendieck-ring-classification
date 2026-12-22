"""At conductor 140 only class 4 and valuations 6,7,8 can remain."""
from itertools import product

from oct140base import (G, J, Y, Z, ONE, ZERO, squareclasses, generators, mod, mul,
                        power, add, scale, tr, gal, dual, dot, NEG, projective,
                        data, obstruction, inverse, reduceq)


def parts(x, c):
    if c == 4:
        return ZERO[:4]+x[4:]
    a, b, _, _, u, v, _, _ = x
    return a, b, -a, -b, u, v, u, v


def low_residues(gens, classes):
    by_class = (2, 3, 4)
    sub = [classes[i] for i in by_class]
    roots = {i: set() for i in by_class}
    for r, j, X in projective(16, gens, sub):
        c = by_class[r]
        assert j == 0
        for x in X:
            if not data(x, j, 16) or obstruction(x, j, 16):
                continue
            b = parts(x, c)
            if c == 4:
                assert not any(mod(x[:4], 4))
                assert mod(x[4:], 4) == (1, 3, 1, 3)
                assert sum(x[4:]) % 8 == 4
            else:
                assert not any(mod(add(x, b, -1), 8))
            roots[c].add(mod(b, 8))
    assert [len(x) for x in roots.values()] == [16, 16, 4]
    return roots


def ratios(x, q):
    v = inverse(x, q)
    return [mul(gal(x, i), v, q) for i in G]


def derivatives(x, q):
    u = ratios(x, q)
    for a in range(1, 8):
        for b in range(a, 8):
            s = add(gal(u[b], NEG[a]), gal(u[a], NEG[b]))
            y = add(add(s, mul(u[a], u[b], q), -1), ONE, -1)
            yield mod(dual(y), q)


def affine23(x):
    # b=x is anti-invariant under tau, while sigma^2 fixes
    # the first half and negates the second half on K^tau.
    ders = list(derivatives(x, 8))
    for a, b, c in product(range(8), repeat=3):
        if not ((a | b | c) % 2):
            continue
        d = (0, 0, a, -a, 0, 0, b, c)
        assert any(dot(v, d) % 8 for v in ders)

    # d now describes (beta-x)/2^(k-2) modulo four, possibly zero.
    U = ratios(x, 8)
    rows = []
    for g in (2, 4):
        u = U[g]
        assert mod(u[2:4], 8) == u[:2] and not any(mod(add(u[4:6], u[6:]), 8))
        assert (u[0]-u[1]) % 4 == 2
        assert u[4] % 2 == int(g == 2)
        rows.append(((u[0]-u[1])//2, u[4], u[5]))
    for a, b, c in product(J, repeat=3):
        d = (0, 0, a, -a, 0, 0, b, c)
        if any(dot(v, d) % 4 for v in ders):
            continue
        E = []
        for g in (2, 4):
            y = add(gal(d, g), mul(U[g], d, 4), -1)
            E.append(mul(y, inverse(x, 4), 4))
        for r, s in product((-2, -1), range(-2, 3)):
            for a1 in {0, 2*(4-r) % 4}:
                for a0, b0, b1 in product(J, repeat=3):
                    if (a0-b0-a1+b1) % 2:
                        continue
                    A = (a0, a1, -a0-2*a1, a1)
                    B = (b0, b1, b0, b1)
                    for (w, y0, y1), e in zip(rows, E):
                        x0 = w*r-y0*s
                        x1 = -w*r-y1*s
                        z0 = dot(A, e[:4])-dot(B, e[4:])
                        z1 = dot(A, e[1:4]+e[:1])-dot(B, e[5:]+e[4:5])
                        if (x0+z0) % 4 or (x1+z1) % 4:
                            break
                    else:
                        raise AssertionError((x, d, r, s, A, B))


def higher4(roots):
    n = 0
    for b in roots:
        for a in product(range(0, 32, 8), repeat=3):
            x = add(b, ZERO[:5]+a)
            D = []
            for r in derivatives(x, 32):
                v = [t-r[3] for t in r[:3]]
                assert all(t % 8 == 0 for t in v)
                D.append(tuple(t//8 for t in v))
            for d in product(J, repeat=3):
                if not any(t % 2 for t in d):
                    continue
                assert any(dot(v, d) % 4 for v in D)
                if all(dot(v, d) % 2 == 0 for v in D):
                    assert all(t % 2 for t in d)
            n += 1
    assert n == 256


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
    V0 = ZERO[:4]+(1, 3, 1, 3)
    n = 0
    for a in V:
        u = mul(z, a, q)
        if any(mod(add(u, ONE), 32)):
            continue
        # u_beta/v_beta = Z*(1+U_h)/(1-U_h).
        num = tuple(t//2 for t in add(ONE, u))
        den = tuple(t//2 for t in add(ONE, u, -1))
        t = mul(mul(V0, num, 64), inverse(den, 64), 64)
        if mod(t, 32) in (ZERO, scale(ONE, 16)):
            assert tr(t) % 64 == 32
            n += 1
    assert n == 16
    print('Dyadic signs, critical residues', len(V), n)


def run():
    gens, classes = generators(), squareclasses()
    roots = low_residues(gens, classes)
    for c in (2, 3):
        for b in roots[c]:
            affine23(b)
    higher4(roots[4])
    hsign(gens, classes[4])
    print('Conductor 140 requires class 4 and integral valuation from 6 through 8')


if __name__ == '__main__':
    run()
