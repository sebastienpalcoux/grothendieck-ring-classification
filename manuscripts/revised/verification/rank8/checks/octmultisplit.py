"""Replay the stable input of size four at valuation seven."""
import os
from functools import lru_cache
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultisection
import octmultitriple

SOURCE = Path(__file__).resolve().with_suffix(".cc")
COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "Split 1963805 1378265 1605",
    "Test 4 987 564739",
    "Test 0 531 1152114",
    "Test 1 19 23448",
    "Test 2 25 103296",
    "Test 3 43 120208",
    "Split left 15159 800 1047 3565603",
]


@lru_cache(maxsize=1)
def _data():
    if not __debug__:
        raise SystemExit("Assertions are required")
    src = octmultisection.records()
    signed = octmultitriple.records()
    folder = TemporaryDirectory()
    exe = Path(folder.name) / "octmultisplit"
    catalog = Path(folder.name) / "split.txt"
    dst = Path(folder.name) / "split.bin"
    execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
             str(SOURCE), "-o", str(exe)], check=True)
    p = execute([str(exe), str(src), str(signed), str(catalog), str(dst)],
                cwd=SOURCE.parent, stdout=PIPE, text=True, check=True)
    assert p.stdout.splitlines() == COUNTS, p.stdout
    assert dst.stat().st_size == 14 * 3565603
    return folder, catalog, dst


def projection(j=0):
    """Projection records, with old index and new count in the count slots."""
    assert j == 0
    return _data()[1]


def records(j=0):
    """Signed lifts referring to the new projection records."""
    assert j == 0
    return _data()[2]


def run():
    records()
    print("Conductor 120. Checked the stable input of size four at valuation seven.")


if __name__ == "__main__":
    run()
