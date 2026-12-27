"""A spherical section in quadratic degree, rank 6.

Exact replay from the exponent and pair bounds, with no input tables.
Names in this file follow the paper. A pair (h, r) has index h and
scale b/r. H and M are computed after multiplication by c*b*b and b
respectively. All loop endpoints are inclusive in the mathematics.
"""

from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations_with_replacement
from math import gcd, isqrt, prod

if not __debug__:
    raise RuntimeError("Run without -O. The internal cross-checks use assertions.")


@lru_cache(maxsize=1024)
def squarefree(n):
    """Squarefree part, for positive n of modest size."""
    p = 2
    while p * p <= n:
        while n % (p * p) == 0:
            n //= p * p
        p += 1
    return n


@lru_cache(maxsize=1024)
def divisors(n):
    small = [i for i in range(1, isqrt(n) + 1) if n % i == 0]
    return tuple(small + [n // i for i in reversed(small) if i * i != n])


def static(b, mass, slots, lower=2):
    """Increasing, with repetitions, reciprocal mass scaled by b."""
    if slots == 0:
        if mass == 0:
            yield ()
        return
    for f in divisors(b):
        if mass * f > b * slots:
            break
        if lower <= f and b <= mass * f:
            for tail in static(b, mass - b // f, slots - 1, f):
                yield (f,) + tail


def fields():
    for c in range(5, 405):
        rad = (
            c // 4 if c % 4 == 0 and (c // 4) % 4 in (2, 3) else c if c % 4 == 1 else 1
        )
        if rad == 1 or squarefree(rad) != rad:
            continue
        stop = min(128**2 + 2, 1 + 5 * 128**2 * gcd(c, 2) // c)
        for y in range(1, isqrt((stop**2 - 4) // c) + 1):
            x = c * y * y + 4
            if isqrt(x) ** 2 == x:
                yield c, isqrt(x)
                break


def count(c, T1, totals, survivors):
    T = [2, T1]
    while T[-1] < 10**64:
        T.append(T1 * T[-1] - T[-2])
    B = [1 if not i % 2 else squarefree(T1 + 2) for i in range(len(T))]
    C = [isqrt((t + 2) // b) for t, b in zip(T, B)]
    assert c % B[1] == 0 and all(b * a * a == t + 2 for a, b, t in zip(C, B, T))
    mu = [a * (t - 2) for a, t in zip(C, T)]

    def energy(h, r):
        return (T[h] - 2) * r * r * (c // B[h])

    def trace_and_norm(h, scale):
        return (B[h] * C[h] * scale) % c == (B[h] * scale * scale) % c == 0

    def scales(n, e, j, d):
        if T[e] <= 5000:
            yield from range(j, 64 * C[e], j)
            return
        # Large exponents. L is L_* and i=-1 denotes case I.
        root = isqrt(d * (T[e] - 2) // B[e])
        assert B[e] * root * root == d * (T[e] - 2) and d % B[e] == 0
        g = gcd(d // B[e], root, mu[e])
        for i in (-1, 0, 1, 2):
            if i >= 0 and (c > 12 or (i == 2 and c != 8)):
                continue
            for L in (1,) if i < 0 else range(2 * C[i], 5 * C[i]):
                if i == 0 and L < c:
                    continue
                if j * C[n] >= 4 * L**3 * d * d * g * g:
                    continue
                for ell in range(2 if c <= 12 else 1, n + 1):
                    for r in divisors(L * g):
                        if r * B[e] % B[ell]:
                            continue
                        m = r * r * B[e] // B[ell]
                        if m == 1:
                            continue
                        u = 4 * L * d * d * (m - 1) // B[e]
                        v = L * g * (T[e] - T[ell])
                        if i < 0:
                            if C[e] + r * C[ell] <= j * C[n]:
                                continue
                            z = gcd(u, v, mu[e] + r * mu[ell])
                            if z > j * C[n]:
                                yield from (b for b in divisors(z) if b % r == 0)
                        else:
                            b, rem = divmod(L * (C[e] + r * C[ell]), L - C[i])
                            if not (rem or b % L or b % r or u % b or v % b):
                                yield b

    def bases():
        for n in range(1, len(T)):
            for e in range(n - 1, -1, -1):
                U = T[n - e]
                if U > 128**2 + 2:
                    break
                if C[e] >= 10**23:
                    continue
                assert T[n] < 10**64
                step = B[n] // gcd(B[n], B[e])
                for j in range(step, isqrt(127 * B[n] // B[e]) + 1, step):
                    a = j * j * B[e] // B[n]
                    d = a * (U - 2)
                    if d >= 128**2 or a * a + 1 >= a * U or j * C[n] >= 64 * C[e]:
                        continue
                    assert d % c == 0 and isqrt(d // c) ** 2 * c == d
                    if energy(n, j) >= gcd(c, 2) * (64 * C[e]) ** 2:
                        continue
                    for b in sorted(set(scales(n, e, j, d))):
                        if b % j or not j * C[n] < b < 64 * C[e]:
                            continue
                        if not trace_and_norm(n, b // j) or not trace_and_norm(e, b):
                            continue
                        if (
                            energy(n, j) > gcd(c, 2) * b * b
                            or energy(e, 1) > gcd(c, 4) * b * b
                        ):
                            continue
                        if energy(e, 1) + 2 * energy(n, j) <= 4 * b * b:
                            yield n, e, j, b

    def spectra(initial, n, e, j, b, signed):
        mass = C[initial[0]] * initial[1]
        pairs = [
            (i, r)
            for i in range(1, n + 1)
            for r in divisors(b)
            if C[i] * r <= b - mass
            and r * B[e] % B[i] == 0
            and (i, r) != (n, j)
            and B[i] * (b // r) ** 2 % c == 0
        ]

        def extras(h):
            if h < 2:
                yield from combinations_with_replacement(pairs, h)
                return
            # Both remaining pairs moving. Match the masses exactly.
            by_mass = defaultdict(list)
            for i, r in pairs:
                by_mass[r * C[i]].append((i, r))
            for i, r in pairs:
                for other in by_mass[b - mass - r * C[i]]:
                    if (i, r) <= other:
                        yield (i, r), other

        for h in range(int(signed), 3):
            for extra in extras(h):
                if signed and c <= 12 and extra[-1][0] == 1:
                    continue
                if any(
                    extra.count((i, r)) == 1 and not trace_and_norm(i, b // r)
                    for i, r in extra
                ):
                    continue
                ps = (initial,) + extra
                left = b - sum(C[i] * r for i, r in ps)
                if left < 0 or (left == 0) != (h == 2):
                    continue
                # ceil(2/sqrt(B_i)) is two for B_i < 4 and one otherwise.
                if (
                    signed
                    and j * C[n]
                    + sum(r * ((2 if B[i] < 4 else 1) - C[i]) for i, r in extra)
                    > mass
                ):
                    continue
                H = sum(energy(i, r) for i, r in ps)
                M = sum(mu[i] * r for i, r in ps)
                if H > gcd(c, 4 if signed else 2) * b * b or M % b:
                    continue
                for gs in static(b, left, 4 - 2 * h):
                    if len(set(ps)) == len(ps):
                        residue = squarefree(prod(c * B[i] for i, r in ps) * prod(gs))
                        if prod(g for g in gs if gs.count(g) > 1) % residue:
                            continue
                    # At exponent zero the pair is two equal rational rows.
                    moving = [(i, r) for i, r in ps if i and B[i] * (b // r) % 2]
                    fixed = list(gs)
                    for i, r in ps:
                        if not i:
                            fixed.extend([b // r] * 2)
                    odd = tuple(sorted(moving)), tuple(sorted(g for g in fixed if g % 2))
                    mod2 = sum(i % 3 != 0 for i, r in ps) if T1 % 2 else 0
                    yield ps, gs, H, M, odd, mod2

    for n, e, j, b in bases():
        ct = totals[int(T[e] > 5000)]
        ct[0] += 1
        signed = list(spectra((e, 1), n, e, j, b, True))
        ct[1] += len(signed)
        if not signed:
            continue
        for ps, gs, H, M, odd, mod2 in spectra((n, j), n, e, j, b, False):
            for ts, hs, J, A, odd_t, mod2_t in signed:
                if 2 * H + J > 4 * b * b or odd != odd_t or mod2 != mod2_t:
                    continue
                if M < A or (M - A) % (4 * b):
                    continue
                ct[2] += 1
                L = Q(
                    sum((C[i] * r) ** 2 for i, r in ps)
                    + sum(2 * (b // g) ** 2 for g in gs),
                    b * b,
                )
                t = Q(C[e], b)
                survivors.append(((c, n, e, j, b), ts, hs, ps, gs, t, L))
                if 1 - t <= 2 * (1 - L):
                    ct[3] += 1


def main():
    totals = [[0] * 4 for _ in range(2)]
    candidates = list(fields())
    survivors = []
    for c, T1 in candidates:
        count(c, T1, totals, survivors)
    print("Quadratic descent:", len(candidates), "fields")
    print("Bases, signed, joint, final:", totals)
    print("Before the last inequality:", survivors)
    assert len(candidates) == 57
    assert totals == [[14378, 157, 1, 0], [448, 2, 0, 0]]
    assert survivors == [
        (
            (8, 3, 1, 1, 56),
            ((1, 1), (2, 2)),
            (2, 4),
            ((3, 1),),
            (2, 4, 28, 28),
            Q(1, 28),
            Q(519, 784),
        )
    ]


if __name__ == "__main__":
    main()
