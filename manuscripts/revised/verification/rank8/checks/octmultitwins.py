"""Disjoint pairs in the four-active-mode branch of conductor 120."""
import os
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultisevenrows
import octmultisplit
from octmultifivepairbound import EPS, MODE, SCALE, bound, lists, upper_energy

SOURCE = Path(__file__).resolve().with_suffix(".cc")
CERT = SOURCE.with_suffix(".txt")
COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "q 16 unit subgroup 32768",
    "Four half pairs 14896 216 36652",
    "Denominator 51764 2304 common 46808 2304",
    "Before real bounds 4512 1152 768 3744",
]


def bounds():
    keys = set()
    for row in CERT.read_text().splitlines():
        v = list(map(int, row.split()))
        assert len(v) == 34
        h = v[0]
        assert h in (1, 2, 3, 6)
        pro = tuple(Q(i, 32) for i in v[1:18])
        assert pro[6] == pro[10] == Q(1, 2)
        assert pro[8] == pro[12] == Q(1, 4)
        data = list(lists(pro))
        x0, y0, lo, x, y, t, u, *r = (Q(i, SCALE) for i in v[18:])
        assert u >= 0 and 0 < lo < Q(1, 7)
        assert bound(data, (), (), x0, y0, 1) > lo + EPS
        if h in (1, 6):
            i = MODE.index(h)
            assert r[-2] > 0
            # Counting i twice gives the cost for 2 times the variance.
            val = bound(data, (2, 4), [(i, i)], x, y, t, u,
                        r[:7], {i: (r[-2], r[-1])})
        else:
            assert r[-2:] == [0, 0] and u > 0
            target = (2,) if h == 2 else (2, 4)
            goal = Q(6 if h == 2 else 18, 100)
            val = bound(data, target, [()], x, y, t, u, r[:7]) - u*goal/8
        assert val > max(upper_energy(a) + t*a for a in (lo, Q(1, 7))) + EPS
        keys.add((h, pro))
    assert len(keys) == 15


def verify(prefix, records):
    if not __debug__:
        raise SystemExit("Assertions are required")
    bounds()
    with TemporaryDirectory() as folder:
        exe = Path(folder) / "octmultitwins"
        execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
                 str(SOURCE), "-o", str(exe)], check=True)
        p = execute([str(exe), str(prefix), str(records), str(CERT)],
                    cwd=SOURCE.parent, stdout=PIPE, text=True, check=True)
        assert p.stdout.splitlines() == COUNTS, p.stdout


@lru_cache(maxsize=1)
def records(j=0):
    assert j == 0
    src = octmultisevenrows.records()
    verify(octmultisplit.projection(), src)
    return src


def run():
    records()
    print("Conductor 120. Two supports of size two are impossible on 51764 signed lifts.")


if __name__ == "__main__":
    run()
