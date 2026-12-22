"""Check signed lifts at dyadic valuation seven by exact local rotations."""
import os
from functools import lru_cache
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultisection

SOURCE = Path(__file__).resolve().with_suffix(".cc")
COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "q 16 unit subgroup 32768",
    "Signed 3935332 14439613 8347649 5530171 5374583 / 896 906 22750",
]


@lru_cache(maxsize=1)
def _data():
    if not __debug__:
        raise SystemExit("Assertions are required")
    src = octmultisection.records(0)
    folder = TemporaryDirectory()
    exe = Path(folder.name) / "octmultilift"
    dst = Path(folder.name) / "lift.bin"
    execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
             str(SOURCE), "-o", str(exe)], check=True)
    p = execute([str(exe), str(src), str(dst)], cwd=SOURCE.parent,
                stdout=PIPE, text=True, check=True)
    assert p.stdout.splitlines() == COUNTS, p.stdout
    assert dst.stat().st_size == 14 * 5374583
    return folder, dst


def records(j=0):
    """One file of signed lifts, with references to octmultisection.records(0)."""
    assert j == 0
    return _data()[1]


def run():
    records()
    print("Conductor 120. Checked the signed lifts at dyadic valuation seven.")


if __name__ == "__main__":
    run()
