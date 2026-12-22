"""Symmetric weights at valuation seven in conductor 120."""
import os
from functools import lru_cache
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultisplit
import octmulticode

SOURCE = Path(__file__).resolve().with_suffix(".cc")
COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "q 16 unit subgroup 32768",
    "Symmetry 16 1728 198 3",
    "Left 12993 737 969 2616743",
]


@lru_cache(maxsize=1)
def _data():
    if not __debug__:
        raise SystemExit("Assertions are required")
    src = octmultisplit.projection()
    signed = octmulticode.records()
    flags = octmulticode.supports()
    folder = TemporaryDirectory()
    exe = Path(folder.name) / "octmultisymmetric"
    dst = Path(folder.name) / "signed.bin"
    execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
             str(SOURCE), "-o", str(exe)], check=True)
    p = execute([str(exe), str(src), str(signed), str(flags), str(dst)],
                cwd=SOURCE.parent, stdout=PIPE, text=True, check=True)
    assert p.stdout.splitlines() == COUNTS, p.stdout
    assert dst.stat().st_size == 14 * 2616743
    return folder, dst


def records(j=0):
    """The signed lifts, with the same projection numbers as octmultisplit."""
    assert j == 0
    return _data()[1]


def run():
    records()
    print("Conductor 120. Checked symmetric weights and the column at twelve.")


if __name__ == "__main__":
    run()
