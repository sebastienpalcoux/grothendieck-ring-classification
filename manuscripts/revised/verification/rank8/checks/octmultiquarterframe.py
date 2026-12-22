"""Balancing contributions of the primitive columns at different phases."""
from functools import lru_cache
import os
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultiquarterloss
import octmultisplit

SOURCE = Path(__file__).resolve().with_suffix(".cc")
COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "q 16 unit subgroup 32768",
    "Type 1 -14 16 0 1044",
    "Type 1 -10 16 0 1176",
    "Type 2 -14 16 0 900",
    "Type 2 -10 8 16 60",
    "Type 2 -10 16 0 1040",
    "Type 3 -14 16 0 1092",
    "Type 3 -10 8 16 60",
    "Type 3 -10 16 0 1232",
    "Type 4 -14 8 8 72",
    "Type 4 -10 8 8 120",
    "Left 4576 38 12 13",
]


def verify(prefix, src, dst):
    if not __debug__:
        raise SystemExit("Assertions required")
    with TemporaryDirectory() as folder:
        exe = Path(folder)/"quarterframe"
        execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
                 str(SOURCE), "-o", str(exe)], check=True)
        p = execute([str(exe), str(prefix), str(src), str(dst)],
                    cwd=SOURCE.parent, stdout=PIPE, text=True, check=True)
        assert p.stdout.splitlines() == COUNTS, p.stdout
    assert dst.stat().st_size == 4576*14


@lru_cache(maxsize=1)
def _data():
    folder = TemporaryDirectory()
    dst = Path(folder.name)/"frame.bin"
    verify(octmultisplit.projection(), octmultiquarterloss.records(), dst)
    return folder, dst


def records():
    return _data()[1]


def run():
    from octmultibranches import totals
    import octmultisevenpeak
    import octmultipairtransport
    assert totals(octmultisplit.projection(), octmultisevenpeak.records(),
                  records(), octmultipairtransport.records()) == (20316, 164, 67, 69)
    print("Conductor 120. The primitive support balance leaves 4576 lifts.")


if __name__ == "__main__":
    run()
