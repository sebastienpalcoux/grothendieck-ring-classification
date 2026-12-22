"""Check the primitive entry and orbit test at q = 32, j = 0."""
import os
from functools import lru_cache
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultisparse

SOURCE = Path(__file__).resolve().with_suffix(".cc")
COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "q 16 unit subgroup 32768",
    "Edge 10910256 1680670 15016692",
    "Edge 9340320 1026978 14700668",
    "Edge 5932676 487717 8445362",
    "Edge 5929292 487717 8445362",
    "After edge 998 1058 38829 17254003",
]


@lru_cache(maxsize=1)
def _data():
    if not __debug__:
        raise SystemExit("Assertions are required")
    src = octmultisparse.records(0)
    folder = TemporaryDirectory()
    exe = Path(folder.name) / "octmultiedge"
    dst = Path(folder.name) / "edge.txt"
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
    print("Conductor 120. Checked the orbit test at dyadic valuation seven.")


if __name__ == "__main__":
    run()
