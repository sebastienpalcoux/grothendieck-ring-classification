"""Check the support of conductor eight in three half masses."""
import os
from functools import lru_cache
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultisection
import octmultifork

SOURCE = Path(__file__).resolve().with_suffix(".cc")
COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "q 16 unit subgroup 32768",
    "Triple 7 7092 0 0",
    "Triple 11 190684 1080 24092",
    "Triple 13 63883 0 2760",
    "Extreme 16 4 180 36416 19200",
    "Triple left 15557 851 864 4257086",
]


@lru_cache(maxsize=1)
def _data():
    if not __debug__:
        raise SystemExit("Assertions are required")
    src = octmultisection.records()
    signed = octmultifork.records()
    folder = TemporaryDirectory()
    exe = Path(folder.name) / "octmultitriple"
    dst = Path(folder.name) / "triple.bin"
    execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
             str(SOURCE), "-o", str(exe)], check=True)
    p = execute([str(exe), str(src), str(signed), str(dst)], cwd=SOURCE.parent,
                stdout=PIPE, text=True, check=True)
    assert p.stdout.splitlines() == COUNTS, p.stdout
    assert dst.stat().st_size == 14 * 4257086
    return folder, dst


def records(j=0):
    """One file of signed lifts, with references to octmultisection.records()."""
    assert j == 0
    return _data()[1]


def run():
    records()
    print("Conductor 120. Checked the three half masses at valuation seven.")


if __name__ == "__main__":
    run()
