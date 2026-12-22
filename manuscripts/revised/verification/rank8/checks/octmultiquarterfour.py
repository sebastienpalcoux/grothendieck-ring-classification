"""Denominator four for the active quarter columns at conductor 120."""
from functools import lru_cache
import os
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultiquarterpropagate
import octmultisplit

SOURCE = Path(__file__).resolve().with_suffix(".cc")
COUNTS = [
    'unit classes 32768 with odd projections 32768 reduction at eight 512',
    'q 16 unit subgroup 32768',
    'Induction tests 4576 13 1152',
    'Four 4384',
    'Groups 4 0 277680',
    'Groups 4 4 357312',
    'Groups 4 8 39584',
    'Groups 4 12 14352',
    'Groups 8 0 1225264',
    'Groups 8 4 503224',
    'Groups 8 8 4464'
]


def verify(prefix, src):
    if not __debug__:
        raise SystemExit("Assertions required")
    with TemporaryDirectory() as folder:
        exe = Path(folder)/"quarterfour"
        execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
                 str(SOURCE), "-o", str(exe)], check=True)
        p = execute([str(exe), str(prefix), str(src)],
                    cwd=SOURCE.parent, stdout=PIPE, text=True, check=True)
        assert p.stdout.splitlines() == COUNTS, p.stdout


@lru_cache(maxsize=1)
def records():
    src = octmultiquarterpropagate.records()
    verify(octmultisplit.projection(), src)
    return src


def run():
    records()
    print("Conductor 120. Denominator-four profiles and support sizes verified.")


if __name__ == "__main__":
    run()
