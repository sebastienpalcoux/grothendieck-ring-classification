"""Test a single primitive mode of conductor 24 at valuation seven."""
import os
from functools import lru_cache
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

from octmultifivepairbound import Q, SCALE, EPS, MODE, lists, bound, upper_energy
import octmultiproper
import octmultisplit

SOURCE = Path(__file__).resolve().with_suffix(".cc")
ANGULAR = {
    (-14, 32): [30000000, 0, 1234841, 205195201, 41357463, 76935541,
                43716416, 15166709, 3485746, 6752685, 10022032, 14313171,
                11897363, 9851306, 869845444, -1561043],
    (-10, 32): [15000000, 15000000, 1217817, 61898847101, 61961154750,
                82254871, 10000000000, 15461023, 3505805, 6988718, 9757560,
                14268505, 11674922, 9830274, 199774709542, -1550995],
    (-10, 28): [30000000, 0, 1234841, 62055946979, 61888505885, 76935541,
                10000000000, 15461023, 3476434, 6931677, 9793446, 14313171,
                11732972, 9874156, 198974555640, -1561043],
}
COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "q 16 unit subgroup 32768",
    "Remaining 385066 3366 373 251",
    "Solitary 42864 228 17 519 31344 2322 2",
]


def angular():
    assert set(ANGULAR) == {(-14, 32), (-10, 32), (-10, 28)}
    i, j = MODE.index(3), MODE.index(6)
    for (r, v), row in ANGULAR.items():
        a = (4*(32+v), 128, 128, 128, 128, 256, 0, 256, 0, 128, 128,
             256, 0, 0, 8*v, 0, 8*r)
        data = list(lists(tuple(Q(k, 256) for k in a)))
        x0, y0, lo, x, y, t, u, *w = (Q(k, SCALE) for k in row)
        assert Q(94, 1000) < lo < Q(1, 7)
        assert len(w) == 9 and u >= 0 and w[7] > 0
        assert all(abs(k) <= 10**6*SCALE for k in row)
        assert bound(data, [i], [[j]], x0, y0, 1) > lo + EPS
        b = bound(data, [i], [[j]], x, y, t, u, w[:7], {j: w[7:]})
        assert b > max(upper_energy(z) + t*z for z in (lo, Q(1, 7))) + EPS


def verify(projections, records, flags, output):
    if not __debug__:
        raise SystemExit("Assertions are required")
    angular()
    with TemporaryDirectory() as folder:
        exe = Path(folder) / "octmultisolitary"
        execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
                 str(SOURCE), "-o", str(exe)], check=True)
        p = execute([str(exe), str(projections), str(records), str(flags), str(output)],
                    cwd=SOURCE.parent, stdout=PIPE, text=True, check=True)
        assert p.stdout.splitlines() == COUNTS, p.stdout


@lru_cache(maxsize=1)
def _data():
    folder = TemporaryDirectory()
    output = Path(folder.name) / "solitary.bin"
    verify(octmultisplit.projection(), octmultiproper.records(),
           octmultiproper.supports(), output)
    assert output.stat().st_size == 14*385066
    return folder, output


def records(j=0):
    assert j == 0
    return _data()[1]


def run():
    records()
    print("Conductor 120. Excluded the isolated primitive mode at 24.")


if __name__ == "__main__":
    run()
