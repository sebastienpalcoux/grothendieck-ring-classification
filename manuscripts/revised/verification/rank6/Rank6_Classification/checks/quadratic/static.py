"""Verify the one-moving-pair table. Python 3.10+, standard library only."""

import json
from collections import Counter
from fractions import Fraction as F
from itertools import permutations, product
from math import isqrt
from pathlib import Path
from sys import argv

from arith import isq, qlower, trace
from rows import R, dot, frames, nonunit
from spectra import spectra

if not __debug__:
    raise RuntimeError("Run without -O. The checks use assertions.")


def indicators(M, N, v, dual, parity):
    signs = [(1,)]
    for j in nonunit:
        if dual[j] != j:
            signs.append((0,))
        elif any((N[i, dual[i], j] + parity * v[i] ** 2 * v[j]) % 2 for i in nonunit):
            signs.append((1,))
        else:
            signs.append((1, -1))
    for nu in product(*signs):
        if all(h % 2 == 0 or all(dot(a, nu) == a[0] for a in data) for h, e, data in M):
            yield nu


def constant(f, s, Q, M, nu):
    cost = s * s + 2 * sum(F(1, g * g) for g in f)
    if Q < qlower(s, s, cost):
        return False
    norm, vacuum = Q * Q, s * Q
    for h, e, data in M:
        b = dot(data[0], nu)  # rational value or trace of a quadratic pair
        norm += F(2 * b * b, len(data) * h * h)
        vacuum += F(2 * b, h * h)
    if norm > 1 or (norm == 1 and vacuum != s):
        return False
    if f == (4, 5, 5, 16) and any(e == 5 for h, e, a in M):
        if Q < 2 * s - 1 + F(2, 5):
            return False
    return True


def energy(c, d, g, factor=1, error=0):
    # Delta = d*sqrt(factor), Gamma = g*sqrt(factor).
    def ok(x, k):
        return c * max(abs(x) - error, 0) ** 2 * factor <= k * k

    if not ok(d, 1):
        return False
    if c % 2 == 0:
        return ok(2 * d + abs(g), 2)
    a = g if c % 8 == 1 else -g
    return ok(g, 1) and ok(2 * d - a, 2) and ok(4 * d - a, 3)


def at_index(c, n, s, H, v, r, N, Q, nu, parity):
    T, B = trace(c, n), dot(v, v)
    jj, tt = s * (T - 2) / B, (T + 2) / (s * B * c)
    if not all(x.denominator == 1 and isq(x.numerator) for x in (jj, tt)):
        return
    j, t = isqrt(jj.numerator), isqrt(tt.numerator)
    if not energy(c, s, Q - 2 * s * dot(v, nu) / (B * j), F(T - 2, T + 2)):
        return
    z = j / (s * B) - r
    if z % 2 != parity:
        return
    if any(a + z * v[i] * v[k] * v[l] < 0 for (i, k, l), a in N.items()):
        return
    for a, b in zip(H, v):
        u = 2 * a + b * j / s
        if (u - c * t * b) % 2 or u < 2 and (2 - u) ** 2 > c * (t * b) ** 2:
            return
    return int(z)


def make_tensor(N, dual, v, z):
    def coeff(i, j, k):
        if not i * j:
            return int(i + j == k)
        if not k:
            return int(dual[i] == j)
        return N[i, j, k] + z * v[i] * v[j] * v[k]

    return [[[coeff(i, j, k) for k in R] for j in R] for i in R]


def canonical(t):
    return min(
        tuple(t[i][j][k] for i, j, k in product((0,) + p, repeat=3))
        for p in permutations(nonunit)
    )


def morita(M, H, v, imaginary):
    # Match the static character table and both dimension coordinates.
    A = (1, 1, -2, 0, 1, 1)
    B = (1, 1, 0, 2, -1, -1)
    C = (1, -1, 0, 0, 1, -1)
    D = (1, -1, 0, 0, -1, 1)
    for p in permutations(nonunit):

        def relabel(a, p=p):
            return tuple(a[j] for j in (0,) + p)

        if relabel(H) != (1, 1, 1, -1, 0, 0) or relabel(v) != (0, 0, 1, 1, 1, 1):
            continue
        if {relabel(a[0]) for h, e, a in M if h == 8 and e == 1} != {A, B}:
            continue
        if not imaginary and {relabel(a[0]) for h, e, a in M if h == 4 and e == 1} == {
            C,
            D,
        }:
            return True
        if imaginary:
            for h, e, a in M:
                if h == 4 and e == -4 and relabel(a[0]) == (2, -2, 0, 0, 0, 0):
                    if relabel(a[1]) in ((0, 0, 0, 0, 1, -1), (0, 0, 0, 0, -1, 1)):
                        return True
    return False


def verify(path):
    stat, out = Counter(), set()
    known = {canonical(r["N"]): r["id"] for r in json.loads(path.read_text())}
    for f, c, s, (n, m), ds, o in spectra(stat):
        for M, H, v, r, N, dual in frames(o, s, ds, stat):
            for parity in (0, 1):
                for nu in indicators(M, N, v, dual, parity):
                    Q = s * dot(H, nu)
                    if not constant(f, s, Q, M, nu):
                        continue
                    stat["signs"] += 1
                    if energy(c, s, Q, error=F(1, 10**9)):
                        assert f == (4, 4, 8, 8) and c == 5 and morita(M, H, v, True)
                        out.add((f, c, "tail", "Gaussian"))
                    for k in range(n, 60, m):
                        z = at_index(c, k, s, H, v, r, N, Q, nu, parity)
                        if z is None:
                            continue
                        t = make_tensor(N, dual, v, z)
                        name = known.get(canonical(t))
                        if not name:
                            if f == (4, 4, 8, 8) and c == 5:
                                assert morita(M, H, v, True)
                                name = "Gaussian"
                            else:
                                assert f == (4, 4, 8, 8) and c == 17 and r + z == 2
                                assert morita(M, H, v, False)
                                name = "real Morita"
                        out.add((f, c, str(k), name))
    print(stat)
    for a in sorted(out):
        print(*a)
    assert stat == Counter(
        coarse=4042,
        spectra=63,
        fields=114,
        frames=10324,
        planes=484,
        integral=198,
        signs=398,
    )
    assert out == {
        ((4, 4, 8, 8), 5, "3", "2.98"),
        ((4, 4, 8, 8), 5, "3", "Gaussian"),
        ((4, 4, 8, 8), 5, "tail", "Gaussian"),
        ((4, 4, 8, 8), 17, "1", "6.1764"),
        ((4, 4, 8, 8), 17, "1", "real Morita"),
        ((4, 4, 12, 12), 12, "2", "2.40"),
        ((4, 4, 12, 12), 12, "2", "2.97"),
        ((5, 5, 5, 5), 29, "1", "2.143"),
    }


if __name__ == "__main__":
    verify(
        Path(argv[1])
        if len(argv) > 1
        else Path(__file__).resolve().parents[2] / "rings.json"
    )
