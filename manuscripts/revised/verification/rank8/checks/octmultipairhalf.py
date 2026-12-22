"""Projected half-integral rows and one energy witness, pair (2,7)."""

from functools import lru_cache
import os
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

from octmultifivepairbound import (
    MODE, COND, Q, lists, sign, lower_root, ROOT, upper_energy, bound,
)

SOURCE = Path(__file__).resolve().with_suffix(".cc")
PROFILE = tuple(Q(t, 256) for t in (
    240, 192, 64, 128, 128, 128, 128, 256, 0, 256, 0, 128, 128, 0, 224, 0, -112,
))
DATA = list(lists(PROFILE))

# Coefficients of q_2 + c q_7 + sum mu_i (q_i^2 - H_i).
C = Q(77434, 10**5)
MU = {2: Q(264311, 10**5), 4: Q(68953, 10**5), 7: Q(844047, 10**5)}
H = {2: Q(1, 36), 4: Q(1, 20), 7: Q(1, 240)}


def triangle(r, t, a, b):
    """Maximum of r X + t Y - a X^2 - b Y^2 for X >= Y >= 0."""
    if r >= 0 and r*b >= max(0, t)*a:
        return r**2/(4*a) + max(0, t)**2/(4*b)
    return max(0, r+t)**2/(4*(a+b))


def top(k, r, s):
    a, b = MU[2], MU[7]
    m = MU[4] if k == 4 else 0
    left = triangle(r, C*s, a+m, b)
    right = triangle(C*s, r, b+m, a)
    return left if k == 2 else right if k == 7 else max(left, right)


def costs():
    yield (top(4, 1, 0) + top(4, 0, 1) + top(1, 1, 1)
           + top(7, 1, 1) + top(7, 1, -1))/4
    for e in (-1, 1):
        base = top(2, 1, 1) + top(7, 1, e)
        yield (base + 2*top(7, 1, -e))/4
        yield (base + 2*top(7, 1, 0) + 2*top(7, 0, -e))/4
        for f in (-1, 1):
            yield (top(2, f, 1) + top(7, 1, e)
                   + 2*top(2, -f, 0) + 2*top(7, 0, -e))/4


def lower():
    """Endpoint minima and the two ends of the convex energy bound."""
    lo = Q(124115, 10**6)
    assert bound(DATA, [], [], Q(3), Q(0), Q(1)) > lo + Q(1, 10**6)
    x, y, u, v, l, h = (Q(t, 10**6) for t in (
        2750144, 734172, 91805, 38789, 137827, 7492147,
    ))
    r = tuple(Q(t, 10**6) for t in (
        663083, 611794, 934849, 1308161, 709478, 1336145, 1519333,
    ))
    tangent = {2: Q(108137, 10**6), 4: Q(209638, 10**6), 7: Q(38931, 10**6)}
    a = {k: 2*MU[k]*tangent[k] for k in MU}
    a[2] += 1
    a[7] += C
    value = x + y - 2*u/3 - 5*v/6 + l*(h + sum(2*t-t*t for t in r))
    for i, w, rows in DATA:
        k, d = MODE[i], COND[i]
        assert w >= 0
        X = x - a.get(k, 0) - l*sum(t*t*sign(k, g) for g, t in enumerate(r, 1))
        Y = y + 2*l*sum(t*sign(k, g) for g, t in enumerate(r, 1))

        def ray(p, q, z):
            f = X*p + Y*q + l*h*z
            root = lower_root(d) + (Q(1, ROOT) if f < 0 else 0)
            return f*root/d - q*{2: u, 7: v}.get(k, 0)

        value += w*min(ray(*row) for row in rows)
    value -= 8*l*max(upper_energy(z) + h*z for z in (lo, Q(1, 7)))
    return value - sum(MU[k]*(H[k]+tangent[k]**2) for k in MU)


def angular():
    assert max(costs()) < Q(68986, 10**6)
    assert lower() > Q(6918, 10**5)


COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "q 16 unit subgroup 32768",
    "Lifts 48 12",
    "Local 262 63 2603 185",
    "Global 14 268 10",
    "Match 2.20.2.0:4 2.144.0.2:4 4.150.1.1:1 4.150.1.1:1 4.150.1.1:7 4.150.1.1:7 8.254.1.1:7 (4)",
    "Match 2.20.2.0:4 2.144.0.2:4 4.150.1.1:1 4.150.1.1:1 8.254.1.1:7 8.254.1.1:7 (4)",
    "Match 2.20.2.0:4 2.144.0.2:4 4.150.1.1:4 4.150.1.1:4 4.150.1.1:7 4.150.1.1:7 8.254.1.1:7 (4)",
    "Match 2.20.2.0:4 2.144.0.2:4 4.150.1.1:4 4.150.1.1:4 8.254.1.1:7 8.254.1.1:7 (4)",
    "Match 4.150.0.2:2 4.150.1.1:7 4.150.1.1:7 4.150.2.0:7 8.254.1.1:7 (105)",
    "Match 4.150.0.2:7 4.150.1.1:2 4.150.1.1:2 4.150.2.0:2 8.254.1.1:7 (105)",
    "Match 4.150.0.2:7 4.150.1.1:2 4.150.1.1:2 4.150.2.0:7 8.254.1.1:7 (105)",
    "Match 4.150.0.2:7 4.150.1.1:7 4.150.1.1:7 4.150.2.0:7 8.254.1.1:7 (105)",
    "Match 4.150.1.1:2 4.150.1.1:2 4.150.2.2:7 8.254.1.1:7 (9)",
    "Match 4.150.1.1:7 4.150.1.1:7 4.150.2.2:7 8.254.1.1:7 (9)",
]


@lru_cache(maxsize=1)
def verify():
    if not __debug__:
        raise SystemExit("Assertions are required")
    import octmultipairtrace
    import octmultisplit
    paths = (octmultisplit.projection(), octmultipairtrace.records(),
             octmultipairtrace.supports())
    with TemporaryDirectory() as folder:
        exe = Path(folder)/"pairhalf"
        execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O2",
                 str(SOURCE), "-o", str(exe)], check=True)
        p = execute([str(exe), *map(str, paths)], cwd=SOURCE.parent,
                    stdout=PIPE, text=True, check=True)
        assert p.stdout.splitlines() == COUNTS, p.stdout
    angular()


def run():
    from octmultipairlists import count
    import octmultisplit, octmultipairtrace
    import octmultipairfinaleight
    assert count(octmultisplit.projection(), octmultipairtrace.records(),
                 octmultipairfinaleight.records(), None, False) == (288, 4, 4, 4)
    verify()
    print("Conductor 120. All 48 pairs (2,7) with nonzero Y120 are excluded.")


if __name__ == "__main__":
    run()
