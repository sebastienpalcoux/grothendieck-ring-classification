"""Check the two moment tests on the proper supports at q = 32, j = 0."""
import os
from functools import lru_cache
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultiedge

SOURCE = Path(__file__).resolve().with_suffix(".cc")
COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "q 16 unit subgroup 32768",
    "Section 3133354 539261 5646676",
    "Section 2865882 506453 5270280",
    "Section 2496646 298393 3709862",
    "After section 977 1054 34735 14439613",
]


@lru_cache(maxsize=1)
def _data():
    if not __debug__:
        raise SystemExit("Assertions are required")
    src = octmultiedge.records(0)
    folder = TemporaryDirectory()
    exe = Path(folder.name) / "octmultisection"
    dst = Path(folder.name) / "section.txt"
    execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
             str(SOURCE), "-o", str(exe)], check=True)
    p = execute([str(exe), str(src), str(dst)], cwd=SOURCE.parent,
                stdout=PIPE, text=True, check=True)
    assert p.stdout.splitlines() == COUNTS, p.stdout
    return folder, dst


def records(j=0):
    """Return the verified file for dyadic valuation seven."""
    assert j == 0
    return _data()[1]


def run():
    records()
    print("Conductor 120. Checked the proper supports at dyadic valuation seven.")


if __name__ == "__main__":
    run()
