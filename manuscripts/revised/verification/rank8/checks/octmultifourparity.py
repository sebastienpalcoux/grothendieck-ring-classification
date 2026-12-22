"""The unequal-parity part of the four-mass calculation."""
import os
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultifourmodes
import octmultisplit
import octmultitwins
from octmultifivepairbound import EPS, MODE, SCALE, bound, lists, upper_energy

SOURCE = Path(__file__).resolve().with_suffix(".cc")
CERT = SOURCE.with_suffix(".txt")
LENGTH = 16048
COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "q 16 unit subgroup 32768",
    "Unequal 3 1576 304",
    "Unequal 6 216 216",
    "Unequal 7 3164 792",
    "Shape 3 024 64",
    "Shape 3 042 240",
    "Shape 3 044 48",
    "Shape 3 048 240",
    "Shape 3 082 192",
    "Shape 3 084 24",
    "Shape 3 088 192",
    "Shape 3 444 48",
    "Shape 6 024 216",
    "Shape 6 042 156",
    "Shape 6 044 156",
    "Shape 6 048 60",
    "Shape 6 444 132",
    "Shape 7 024 40",
    "Shape 7 082 752",
    "Shape 7 088 736",
    "Ending 16048 296 124 52",
]


def bounds():
    entries = set()
    for line in CERT.read_text().splitlines():
        v = list(map(int, line.split()))
        assert len(v) == 33
        pro = tuple(Q(a, 32) for a in v[:17])
        data = list(lists(pro))
        x0, y0, lo, x, y, t, u, *r = (Q(i, SCALE) for i in v[17:])
        assert u > 0 and r[-2] > 0 and 0 < lo < Q(1, 7)
        assert bound(data, (), (), x0, y0, 1) > lo + EPS
        i = MODE.index(1)
        val = bound(data, (2,), [(i,)], x, y, t, u, r[:7], {i: (r[-2], r[-1])})
        assert val > max(upper_energy(a) + t*a for a in (lo, Q(1, 7))) + EPS
        entries.add(pro)
    assert len(entries) == 4


def verify(prefix, base, src, mask, dst, flags):
    if not __debug__:
        raise SystemExit("Assertions required")
    bounds()
    with TemporaryDirectory() as folder:
        exe = Path(folder) / "octmultifourparity"
        execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
                 str(SOURCE), "-o", str(exe)], check=True)
        p = execute([str(exe), str(prefix), str(base), str(src), str(mask),
                     str(CERT), str(dst), str(flags)], cwd=SOURCE.parent,
                    stdout=PIPE, text=True, check=True)
        assert p.stdout.splitlines() == COUNTS, p.stdout
        assert dst.stat().st_size == LENGTH*14 and flags.stat().st_size == LENGTH


@lru_cache(maxsize=1)
def _data():
    folder = TemporaryDirectory()
    records = Path(folder.name)/"unequal.bin"
    bits = Path(folder.name)/"unequal.mask"
    verify(octmultisplit.projection(), octmultitwins.records(),
           octmultifourmodes.records(), octmultifourmodes.flags(), records, bits)
    return folder, records, bits


def records(j=0):
    assert j == 0
    return _data()[1]


def flags():
    return _data()[2]


def run():
    import octmultisevenlead
    import octmultipairbalanced
    import octmultiphaseorbits
    from octmultibranches import totals
    n = totals(octmultisplit.projection(), octmultisevenlead.records(), records(),
               octmultipairbalanced.records(), octmultiphaseorbits.records())
    assert n == (39970, 562, 186, 107)
    print("Conductor 120. The unequal parity test leaves 16048 lifts in all.")


if __name__ == "__main__":
    run()
