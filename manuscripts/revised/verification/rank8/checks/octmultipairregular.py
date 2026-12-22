"""Valuation seven. The regular groups in the further pairs."""
import os
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultipairsmall as prior
import octmultisplit
from octmultifivepairbound import MODE, COND, bound, lists, lower_root, sign, upper_energy
from octmultieightangle import divided

SOURCE = Path(__file__).resolve().with_suffix(".cc")
COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "q 16 unit subgroup 32768",
    "Universal 128000 0 0 0 1024 0 0 2048 43008",
    "Regular 68 28 1625 4664 3372 1480 1320",
    "Eight 147296 1051 340 162",
]


def angular():
    lifted = [240, 128, 128, 256, 0, 256, 0, 256, 0, 128, 128, 128, 128, 0, 224, 0, -112]
    profile = tuple(Q(x, 256) for x in lifted)
    data = list(lists(profile))
    lo, hi = Q(123, 1000), Q(1, 7)
    assert bound(data, (), [()], Q(3, 2), Q(3, 4), 1) > lo+Q(1, 2000)
    x, y, t, u, *rates = (Q(j, 100) for j in (2026, 460, 785, 1277, 144, 55, 44, 95, 154, 93, 130))
    f = x+y+t+sum(2*v-v*v for v in rates)-u/lower_root(32)
    for i, w, rays in data:
        l = MODE[i]
        a = x-sum(v*v*sign(l, g) for g, v in enumerate(rates, 1))
        if l == 1:
            a -= u
        if l == 3:
            a -= u/2
        b = y+2*sum(v*sign(l, g) for g, v in enumerate(rates, 1))
        f += w*min(divided(a*p+b*q+t*z, COND[i]) for p, q, z in rays)
    assert f/8 > Q(2134, 1000)
    assert max(upper_energy(z)+t*z for z in (lo, hi)) < Q(2122, 1000)


@lru_cache(maxsize=1)
def _data():
    if not __debug__:
        raise SystemExit("Assertions are required")
    angular()
    sources = (octmultisplit.projection(), prior.records(), prior.supports())
    folder = TemporaryDirectory()
    path = Path(folder.name)
    exe, dst = path/"regular", path/"eight.bin"
    execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
             str(SOURCE), "-o", str(exe)], check=True)
    p = execute([str(exe), *map(str, sources), str(dst)],
                cwd=SOURCE.parent, stdout=PIPE, text=True, check=True)
    assert p.stdout.splitlines() == COUNTS, p.stdout
    assert dst.stat().st_size == 14*147296
    return folder, dst


def records(j=0):
    assert j == 0
    return _data()[1]


def run():
    records()
    import octmultithreefinish
    import octmultiscalar
    from octmultibranches import totals
    assert totals(octmultisplit.projection(), octmultithreefinish.records(), records(),
                  octmultiscalar.records()) == (373880, 3175, 518, 377)
    print("Conductor 120. Excluded the regular groups in the further pairs.")


if __name__ == "__main__":
    run()
