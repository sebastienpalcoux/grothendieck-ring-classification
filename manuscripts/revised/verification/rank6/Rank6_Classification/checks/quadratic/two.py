"""Positive quadratic case with two moving pairs. Standard library only."""

import json
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import permutations, product
from math import gcd, isqrt, lcm
from pathlib import Path
from sys import argv

from arith import B1, fundamental, isq, lowroot, qlower, qupper, trace, uroot
from rows import R, candidates, dot, nonunit, recover, rows
from static import canonical, indicators, make_tensor

if not __debug__:
    raise RuntimeError("Run without -O. The checks use assertions.")


def square(x):
    return x >= 0 and isq(x.numerator) and isq(x.denominator)


def root(x):
    assert square(x)
    return F(isqrt(x.numerator), isqrt(x.denominator))


@cache
def parameters(c, h):
    T = trace(c, h)
    B = B1(c) if h % 2 else 1
    C = isqrt((T + 2) // B)
    assert C * C * B == T + 2
    return T, B, C, F(T - 2, T + 2)


def positive(a, b, c):
    # sign of a+b*sqrt(c)
    if b <= 0:
        return a > 0 and a * a > c * b * b
    return a >= 0 or a * a < c * b * b


def short(c):
    m = 1
    while trace(c, m) < 1024:
        T, B, C, rho = parameters(c, m)
        for k in range(C + 1, 1025):
            M, N = k * B * C, k * k * B
            if M % c or N % c:
                continue
            V = isqrt((M * M - 4 * N) // c)
            assert M * M - 4 * N == c * V * V
            if positive(M - 2048, V, c):
                break
            z = F(C, k)
            if c * rho * z * z < 1:
                yield m, k, z, (M, V, N)
        m += 1


@cache
def static_bounds(f, g):
    groups = [(t, r) for t, r in Counter((f, g)).items()]
    ranges = [
        (r,) if t % 2 else range(-t, t + 1, 2 if r == 1 else 1) for t, r in groups
    ]
    out = []
    for vals in product(*ranges):
        w = sum(F(b, t) for b, (t, r) in zip(vals, groups))
        if f == g == 4 and w == 1:
            continue
        n0 = sum(F(b * b, r * t) for b, (t, r) in zip(vals, groups))
        cost = sum(F(2 * b * b, r * t * t) for b, (t, r) in zip(vals, groups))
        if n0 <= 6 and cost + (1 - w) ** 2 / 2 <= 1:
            out.append((w, n0))
    return out


def common_four(c, m, z):
    return (z + F(1, 4)).denominator % 2 == 0 or (c == 5 and m % 3 != 0)


def allowed(c, m, k, z, s, f, g, x, p, qmin, qmax):
    a, C = (4, 3) if c % 2 else (2, 2)
    for w, n0 in static_bounds(f, g):
        if f == g == 4 and common_four(c, m, z) and w:
            continue
        if a * (s + z) + 1 - w > C * uroot(F(2, c)) + 2 * a * p + 2 * uroot(
            (6 - n0) * p
        ):
            continue
        if (c, m, k) == (5, 1, 2):
            if not qmin <= 1 - w <= qmax or 4 * s + 1 - w > 1 + 8 * x + 2 * uroot(
                (6 - n0) * x
            ):
                continue
        return True
    return False


def spectra(stat):
    for c in (5, 8, 12):
        for m, k, z, h in short(c):
            M, V, N = h
            T, B, C, rho = parameters(c, m)
            dmax = uroot(F(1, c) - rho * z * z)
            pH = (M - V * lowroot(c)) / (2 * N)
            for f in range(4, 128):
                if 1 - z - F(4, f) > dmax:
                    break
                for g in range(f, 128):
                    s = 1 - z - F(1, f) - F(1, g)
                    if s <= 0:
                        continue
                    if s - F(2, g) > dmax:
                        break
                    L = lcm(f, g, k)
                    x = min(pH, s * (1 - lowroot(rho)) / 2)
                    if L * L * s * s > 2:
                        x = min(x, 1 / (L * L * s - 2 / s))
                    if s - 2 * x > dmax:
                        continue
                    cost = s * s + z * z + F(2, f * f) + F(2, g * g)
                    if 1 - s > 2 * (1 - cost):
                        continue
                    qmin, qmax = qlower(s, s, cost), qupper(s, c, x)
                    if qmin > qmax or not allowed(
                        c, m, k, z, s, f, g, x, x + pH, qmin, qmax
                    ):
                        continue
                    stat["denominators"] += 1
                    disc = [1]
                    if f == g:
                        disc += [
                            e
                            for e in range(-f, f + 1)
                            if e
                            and fundamental(e)
                            and (2 * f) % e == 0
                            and (e > 0 or f % e == 0)
                        ]
                    A = int(L * s)
                    a = gcd(A, L)
                    for parity in (0, 1):
                        bn = B1(c) if parity else 1
                        modulus = a * gcd(A * A * bn, L // a)
                        if (4 * A - int(L * z) * (T - 2)) % modulus:
                            continue
                        for e in disc:
                            if isq(bn * B * f * g * abs(e)):
                                stat["profiles"] += 1
                                yield (c, m, k, f, g, e, parity), h, s, z, bn


def complete(key, h, s, z, bn, stat):
    c, m, k, f, g, e, parity = key
    M, V, N = h
    for E in rows([(f, 1), (g, 1)] if e == 1 else [(f, e)]):
        if f == g == 4 and e == 1 and common_four(c, m, z):
            if any(bool(a) != bool(b) for a, b in zip(E[0][2][0], E[1][2][0])):
                continue
        prev = tuple(a for t, d, data in E for a in data)
        keys = tuple(zip(*prev))
        for b, o in candidates(M // c, 0, prev, keys):
            if min(b) >= 0 or max(b) <= 0:
                continue
            for a, _ in candidates(M - 4, 2, prev, o):
                if dot(a, b) != V or any((u - c * v) % 2 for u, v in zip(a, b)):
                    continue
                table = E + ((h, c, (a, b)),)
                yield from recover(
                    table, s, stat, lambda B: square(s * B * c * bn), False
                )


def indices(key, h, s, z, bn):
    c, m, k, f, g, e, parity = key
    M, V, N = h
    Tm, Bm, Cm, rhom = parameters(c, m)
    for n in range(m + (parity - m) % 2, 60, 2):
        T, _, C, rho = parameters(c, n)
        b = C / s
        if b.denominator != 1 or b % lcm(f, g, k) or (b // k) * bn % Bm:
            continue
        if b * b * bn % c or b * bn * C % c:
            continue
        if not positive(b * bn * C - M, b * root(F(bn * (T - 2), c)) - V, c):
            continue
        if ((T - 2) * s + (Tm - 2) * z).denominator != 1:
            continue
        if c * (rho * s * s + rhom * z * z) <= 1:
            yield n


def nonnegative_frame(n, c, s, H, v, r, table, parity):
    T = trace(c, n)
    B = dot(v, v)
    rr = (T - 2) / (s * B**3)
    tt = (T + 2) / (s * B * c)
    if not square(rr) or not square(tt) or tt.denominator != 1:
        return
    t, U = root(tt), root(rr)
    if (U - r) % 2 != parity:
        return
    for a, b in zip(H, v):
        if (2 * a + (U * B - c * t) * b) % 2 or positive(
            2 - 2 * a - U * B * b, -t * b, c
        ):
            return
    z = int(U - r)
    if any(val + z * v[i] * v[j] * v[l] < 0 for (i, j, l), val in table.items()):
        return
    return z


def rotations(n, c, s, Q, v, nu, dH, gH):
    if n is None:
        # At n>=60 replace Delta and gamma by s and Q with a safe slack.
        d, g, factor, error = s, Q, 1, F(1, 10**9)
    else:
        T = trace(c, n)
        r = root(F(T - 2, c * (T + 2)))
        d = s * r
        g = Q * r - 2 * dot(v, nu) * root(s / (dot(v, v) * c * (T + 2)))
        factor, error = c, 0

    def ok(a, e, C):
        return (
            c
            * (
                max(abs(a * d + e * g) - error, 0) ** 2 * factor
                + c * (a * dH + e * gH) ** 2
            )
            <= C * C
        )

    if not ok(1, 0, 1):
        return False
    if c % 2 == 0:
        return ok(2, 1, 2) and ok(2, -1, 2)
    sign = 1 if c % 8 == 5 else -1
    return ok(0, 1, 1) and ok(2, sign, 2) and ok(4, sign, 3)


def solutions(stat):
    for key, h, s, z, bn in spectra(stat):
        c, m, k, f, g, e, p = key
        M, V, N = h
        trials = tuple(indices(key, h, s, z, bn))
        lower = qlower(s, s, s * s + z * z + F(2, f * f) + F(2, g * g))
        for E, H, v, r, table, du in complete(key, h, s, z, bn, stat):
            a, b = E[-1][-1]
            for parity in (0, 1):
                for nu in indicators(E[:-1], table, v, du, parity):
                    Q = s * dot(H, nu)
                    if Q < lower:
                        continue
                    dH = F(V, N)
                    gH = F(V * dot(a, nu) - M * dot(b, nu), 2 * N)
                    if N % 2:
                        if gH != (-dH if c % 8 == 5 else dH):
                            continue
                        if F(M * dot(a, nu) - c * V * dot(b, nu), 2 * N) != z:
                            continue
                    stat["signs"] += 1
                    assert not rotations(None, c, s, Q, v, nu, dH, gH)
                    for n in trials:
                        shift = nonnegative_frame(n, c, s, H, v, r, table, parity)
                        if shift is None or not rotations(n, c, s, Q, v, nu, dH, gH):
                            continue
                        yield (
                            key,
                            n,
                            H,
                            v,
                            r + shift,
                            s,
                            make_tensor(table, du, v, shift),
                        )


def exceptional(H, v, U, s, t, G):
    # Identify the three cases used in the last Morita argument.
    B = dot(v, v)
    assert B * U == t and all(G[i][i][0] for i in R)
    for g, A, B0, X, Y in permutations(nonunit):
        if H[g] != 1 or v[g] or not G[g][X][Y] or H[A] != 2 or v[A]:
            continue
        if H[X] or v[X] != 1 or H[Y] or v[Y] != 1:
            continue
        if not G[g][A][A] or not G[g][B0][B0]:
            continue
        if t == 15 and s * B == F(1, 5):
            if H[B0] == 2 and not v[B0] and G[A][A][B0] and G[B0][B0][A]:
                return "D10"
        if t in (2, 4) and s * B == 1:
            if not H[B0] and v[B0] == 2 and G[A][A][A] and G[A][X][B0]:
                return "S3"
    raise AssertionError("Unexpected array")


def verify(path):
    stat, out = Counter(), set()
    known = {canonical(r["N"]): r["id"] for r in json.loads(path.read_text())}
    for key, n, H, v, U, s, G in solutions(stat):
        name = known.get(canonical(G))
        if name is None:
            t = {(5, 4): 15, (5, 3): 4, (8, 1): 2}[key[0], n]
            name = exceptional(H, v, U, s, t, G)
        out.add((key, n, name))
    print(stat)
    for a in sorted(out):
        print(*a)
    assert stat == Counter(
        denominators=193, profiles=69, frames=2776, planes=185, integral=103, signs=344
    )
    assert out == {
        ((5, 1, 2, 5, 5, 5, 0), 2, "3.218"),
        ((5, 1, 2, 5, 5, 5, 0), 4, "D10"),
        ((5, 1, 3, 4, 4, 1, 1), 3, "S3"),
        ((5, 1, 4, 5, 5, 5, 0), 4, "6.1712"),
        ((8, 1, 6, 4, 4, 1, 1), 1, "S3"),
    }


if __name__ == "__main__":
    verify(
        Path(argv[1])
        if len(argv) > 1
        else Path(__file__).resolve().parents[2] / "rings.json"
    )
