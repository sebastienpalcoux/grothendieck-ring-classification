"""Short orbit tests for three half masses at valuation seven."""
import os
from functools import lru_cache
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultisolitary
import octmultisplit

SOURCE = Path(__file__).resolve().with_suffix(".cc")
COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "q 16 unit subgroup 32768",
    "Three 7 332 7092 5340",
    "Three 11 5850 130928 58544",
    "Three 13 1157 39352 26336",
    "Remaining 297914 2714 371 251",
]


def verify(projections, records, output):
    if not __debug__:
        raise SystemExit("Assertions are required")
    with TemporaryDirectory() as folder:
        exe = Path(folder) / "octmultithreehalf"
        execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
                 str(SOURCE), "-o", str(exe)], check=True)
        p = execute([str(exe), str(projections), str(records), str(output)],
                    cwd=SOURCE.parent, stdout=PIPE, text=True, check=True)
        assert p.stdout.splitlines() == COUNTS, p.stdout


@lru_cache(maxsize=1)
def _data():
    folder = TemporaryDirectory()
    output = Path(folder.name) / "threehalf.bin"
    verify(octmultisplit.projection(), octmultisolitary.records(), output)
    assert output.stat().st_size == 14*297914
    return folder, output


def records(j=0):
    assert j == 0
    return _data()[1]


def run():
    records()
    print("Conductor 120. Three half masses force X8 = 0 and Y8 = -1/2.")


if __name__ == "__main__":
    run()
