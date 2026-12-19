"""Two formal codegrees four, separated Perron labels. No census inputs."""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import combinations, combinations_with_replacement as reps, permutations
from math import gcd, isqrt, lcm

from fourblocks import allowed
from puquadratic import dot, orth, planes, sf


def shapes():
    """Check the separated column patterns with all supplementary rows static."""
    for h, x, y, M in allowed():
        if h[2] == h[3] or (x[0] == 2 and M == (0, 0, 0)):
            continue
        if x[0] % 2 and any(not x[i] % 2 and h[i] < 2 for i in range(4, 8)):
            continue
        if any(sum(x[i] % 2 for i in range(8) if h[i] == k) % 2 for k in set(h)):
            continue
        V = list(zip(x[4:], y[4:]))
        assert max(Counter(V).values()) <= 2
        H = sum(i % 2 for i in x[4:])
        assert H in (2, 4)
        if H == 2:
            assert h[2:4] == (0, 1) and not x[0] % 2
            assert sorted(z for z in V if z[0] % 2) == [(-1, 1), (1, -1)]
        triples = [k for k in h[2:4] if k < 2 and h.count(k) == 3]
        if triples:
            assert x[0] % 2 == 0
            for k in triples:
                i = h.index(k, 4)
                assert x[i] % 2
                if V.count(V[i-4]) > 1:
                    assert M == (2, 2, 2) and x[:2] == (2, 0) and y[:2] == (0, 2)
                    assert sorted(V) == [(-1, 1)]*2+[(1, -1)]*2
        else:
            assert h[2:4] == (0, 1) and h.count(0) == h.count(1) == 4
            if x[0] % 2:
                assert V[0] == V[1] != V[2] == V[3]
            else:
                assert H == 2
        yield h, x, y, triples


@cache
def divisors(n):
    return sorted({j for i in range(1, isqrt(n)+1) if n % i == 0
                   for j in (i, n//i) if j >= 4})


def tails():
    # Small reciprocal sum. At least one of the first three is high.
    for a in range(4, 10):
        for b in range(a, 1+3//(Q(119, 240)-Q(1, a))):
            for c in range(b, 1+2//(Q(119, 240)-Q(1, a)-Q(1, b))):
                if all(x % 8 for x in (a, b, c)):
                    continue
                r = Q(1, 2)-Q(1, a)-Q(1, b)-Q(1, c)
                if r <= 0:
                    continue
                assert r >= Q(1, 120)
                for d in range(max(1+1//r, c), 1+1//(r-Q(1, 240))):
                    yield a, b, c, d

    # A three-label block containing one Perron label.
    for g in range(8, 512, 8):
        for k in range(1, 50, 2):
            L = g*k
            ds = divisors(L)
            for a in ds:
                if (L//a) % 2 == 0:
                    continue
                for b, d in reps(ds, 2):
                    U = L//2-k-L//a-L//b-L//d
                    if (0 < U and U*k*k < 10*L and 240*U >= L
                            and 4*U <= L and lcm(a, b, d, g) == L):
                        yield tuple(sorted((g, a, b, d)))

    # Two four-label blocks. First T=66, then the larger block mass.
    yield from reps((8, 16, 32, 64), 4)
    for a in (8, 12):
        for b in range(a, 286, 4):
            if 2000*(a+b) < 257*a*b:
                continue
            for k in range(1, 16):
                L = lcm(a, b)*k
                ds = [z for z in divisors(L) if z % 4 == 0 and z >= 8]
                for d, e in reps(ds, 2):
                    U = L//2-L//a-L//b-L//d-L//e
                    if (0 < U and U*k*k < 10*L and 4*U <= L
                            and lcm(a, b, d, e) == L):
                        yield tuple(sorted((a, b, d, e)))


def spectra():
    counts = [0, 0, 0]
    for a in sorted(set(tails())):
        L = lcm(4, *a)
        U = L//2-sum(L//j for j in a)
        if U % 2 or U*4 > L or U <= 0:
            continue
        d = gcd(U, L)
        if d & (d-1):
            continue
        V = L & -L
        if V >= 8 and U % 4 != 2:
            continue
        if V == 4 and any(j % 4 or j == 4 for j in a):
            continue
        if V > 4 and sum(j % V == 0 for j in a) not in (2, 4):
            continue
        counts[0] += 1
        # m odd and m*(U/2)^2=1 modulo L/4.
        mod = L//4
        m0 = pow(U//2, -2, mod)
        if mod % 2:
            m0 += mod*(1-m0 % 2)
            mod *= 2
        for m in range(m0, (10*L-1)//U+1, mod):
            T = m*U**2-2
            if T <= 16:
                continue
            counts[1] += 1
            c = sf(T-2)*sf(T+2)
            if c % 8 != 1 or c <= 1 or c*U**2*(T-2) > (T+2)*L**2:
                continue
            counts[2] += 1
            yield a, L, U, m, T, c
    print("  tails, traces, discriminant test", *counts)
    assert counts == [6267, 4277, 99]


def placed(z, patterns):
    a, L, U, m, _, _ = z
    V = L & -L
    for h, x, y, triples in patterns:
        if x[0] % 2 != (V == 4):
            continue
        for t in sorted(set(permutations(a))):
            if any(x[j] % 2 != (t[j-4] % V == 0) for j in range(4, 8)):
                continue
            if any(k < 2 and (f % 4 or f == 4) for k, f in zip(h[4:], t)):
                continue
            blocks = {i: [f for k, f in zip(h[4:], t) if k == i] for i in set(h)}
            if any(sum(Q(1, f) for f in blocks[i]).denominator % 2 == 0
                   for i in blocks if i >= 2 and i != h[3]):
                continue
            if any(U*m*(L//lcm(4, *blocks[k]))**2 >= 10*L
                   for k in (triples or [0, 1])):
                continue
            yield h, x, y


def exceptional():
    for f in range(68, 1024, 136):
        L, U = 2*f, f//2-4
        x, y = 2, 66
        while y <= (U*U*L**4+2*L*L)**2+2:
            assert (y-2) % L or (y+2) % (U*U)
            x, y = y, 66*y-x


def fourrows(c, D):
    # The two roots of c modulo eight can be represented by p and -p modulo four.
    p = 1 if c % 16 == 1 else 3
    masks = {tuple(i for i, z in enumerate(D) if (z[2]+s*z[3]) % 4)
             for s in (p, -p)}
    if len(masks) < 2:
        return
    for u, v in combinations(orth(D, 4), 2):
        if dot(u, v):
            continue
        if {tuple(i for i, z in enumerate(row) if z) for row in (u, v)} == masks:
            yield u, v


def remaining(D, pair):
    def rows(f):
        return [x for x in orth(D, f) if all(not dot(x, y) for y in pair)]

    assert not rows(4)
    f, g = rows(8), rows(16)
    assert len(f) == len(g) == 2
    Z = list(pair)+f+g
    assert all(not dot(x, y) for x, y in combinations(Z, 2))
    # d_1=(1+sqrt(17))/2, D=272+64 sqrt(17).
    a, b = D[0][2:]
    assert a == b == 1
    r = a**3+3*17*a*b*b
    s = 3*a*a*b+17*b**3
    coeff = Q(272*r-64*17*s, 4*4352)
    coeff += sum(Q(x[0]**3, dot(x, x)) for x in Z)
    print("  first cube", coeff)
    assert coeff == Q(1, 8)


def move():
    for c, T, B, C in ((17, 66, 17, 2), (33, 46, 3, 4)):
        for f in (8, 12):
            for a in range(4, (4096*C)//T+1, 4):
                L = lcm(4, f, a)
                w = C*L//a
                U = L//2-2*(L//f)-w
                if U <= 0 or (f == 12 and (w != L//6 or c != 17)):
                    continue
                if a*a*B % c:
                    continue
                X, Y, n = 2, T, 1
                while True:
                    X, Y, n = Y, Y*T-X, n+1
                    if Y > (U*U*L**4+2*L**2)**2+2:
                        break
                    Bn = B if n % 2 else 1
                    k, r = divmod(isqrt((Y+2)//Bn)*L, U)
                    if r or k % f or (k & -k) != (f & -f) or k % a:
                        continue
                    if n % 2 == 0 and (k//a) % B:
                        continue
                    if f == 8 and n % 2 == 0:
                        continue
                    if any((U*(Y**i-2**i)+w*(T**i-2**i)) % L for i in range(1, 5)):
                        continue
                    if c*(Q(U*U*(Y-2), Y+2)+Q(w*w*(T-2), T+2)) > L*L:
                        continue
                    yield c, f, a, n, L, U, k, Y


def run():
    print("Two fours, separated Perron residues")
    exceptional()
    W = list(shapes())
    assert len(W) == 71
    counts = []
    for z in spectra():
        S = list(placed(z, W))
        if not S:
            continue
        a, L, U, m, T, c = z
        assert all(h[2:4] == (0, 1) for h, x, y in S)
        assert sum(f % (L & -L) == 0 for f in a) == 2
        P = list(planes(c, T, L, U, sf(T-2)))
        F = [(D, pair) for D in P for pair in fourrows(c, D)]
        print(" ", a, T, c, len(P), len(F))
        counts.append((len(P), len(F)))
        if F:
            if a == (8, 8, 272, 272):
                assert sf(c*m) == 17
            else:
                assert (a, c, T, L, U) == ((8, 8, 16, 16), 17, 66, 16, 2)
                for D, pair in F:
                    remaining(D, pair)
    assert counts == [(1, 0), (4, 1), (1, 0), (102, 0), (78, 2)]
    H = list(move())
    assert [(c, f, a, n) for c, f, a, n, *_ in H] == [
        (17, 8, 12, 3), (17, 8, 12, 5), (17, 8, 28, 9)]
    print("  supplementary pair, scale and index", [(z[2], z[3]) for z in H])
    assert all(not list(planes(c, T, L, U, 1)) for c, f, a, n, L, U, k, T in H)


if __name__ == "__main__":
    run()
