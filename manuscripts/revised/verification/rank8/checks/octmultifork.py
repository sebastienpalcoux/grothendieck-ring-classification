"""Check the support of conductor eight in two or three primitive modes."""
import os
from functools import lru_cache
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultisection
import octmultilift

SOURCE = Path(__file__).resolve().with_suffix(".cc")
COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "q 16 unit subgroup 32768",
    "Fork residues 2944 0 3584 0",
    "Fork 2 42864 0 0",
    "Fork 3 1221502 9744 0",
    "Fork 5 353319 0 0",
    "Fork 7 11040 1050 0",
    "Fork 9 2013308 29008 0",
    "Fork 10 286862 0 0",
    "Fork 11 208940 431424 33424",
    "Fork 13 71747 71456 9843",
    "Fork 14 12 0 0",
    "Fork 15 74344 0 0",
    "Fork loss 24 576 384",
    "Fork left 16194 851 864 4283938",
]


def angular():
    # L5=1/8, t=v=7/8. At conductor five only the first two
    # masses contribute. The remaining mass is at (0,0,0).
    from fractions import Fraction as Q
    from octmultifivepairbound import MODE, lists, bound, upper_energy
    p = [Q(x, 16) for x in (14, 12,4, 12,4, 8,8, 16,0, 8,8, 16,0, -8,14,0,-3)]
    t, v = p[0], p[-3]
    assert t == v == Q(7, 8)
    p[-3] = 2*t - 1  # request the first two masses from lists()
    data = list(lists(p))
    assert data.pop()[:2] == (6, Q(1, 8))
    target = [MODE.index(2)]
    lo = Q(1285, 10000)
    assert bound(data, target, [()], 3, 0, 1) > lo + Q(1, 10**5)
    x, y, h, u, *r = (Q(i, 1000) for i in
                       (15439,5419,6021,6315, 767,1188,913,529,874,1602,1175))
    a, b, c, d = (Q(i, 1000) for i in (20194,-217,39940,-97))
    assert 0 < a <= c
    weights = {MODE.index(4): (a,b), MODE.index(5): (c,d)}
    low = bound(data, target, [()], x, y, h, u, r, weights)
    # The angular penalty is divided by eight as part of the bound.
    low -= u*u*(1/a+1/c)/64
    assert all(low > upper_energy(z) + h*z + Q(1, 10000) for z in (lo, Q(1,7)))


@lru_cache(maxsize=1)
def _data():
    if not __debug__:
        raise SystemExit("Assertions are required")
    angular()
    src = octmultisection.records()
    signed = octmultilift.records()
    folder = TemporaryDirectory()
    exe = Path(folder.name) / "octmultifork"
    dst = Path(folder.name) / "fork.bin"
    execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
             str(SOURCE), "-o", str(exe)], check=True)
    p = execute([str(exe), str(src), str(signed), str(dst)], cwd=SOURCE.parent,
                stdout=PIPE, text=True, check=True)
    assert p.stdout.splitlines() == COUNTS, p.stdout
    assert dst.stat().st_size == 14 * 4283938
    return folder, dst


def records(j=0):
    """One file of signed lifts, with references to octmultisection.records()."""
    assert j == 0
    return _data()[1]


def run():
    records()
    print("Conductor 120. Checked the two- and three-mode support test at valuation seven.")


if __name__ == "__main__":
    run()
