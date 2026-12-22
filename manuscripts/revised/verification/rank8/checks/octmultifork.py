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
    "Fork 3 1221502 10320 0",
    "Fork 5 353319 0 0",
    "Fork 7 11040 1050 0",
    "Fork 9 2013308 29008 0",
    "Fork 10 286862 0 0",
    "Fork 11 208940 431424 33424",
    "Fork 13 71747 71456 9843",
    "Fork 14 12 0 0",
    "Fork 15 74344 0 0",
    "Fork left 16194 851 864 4283938",
]


@lru_cache(maxsize=1)
def _data():
    if not __debug__:
        raise SystemExit("Assertions are required")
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
