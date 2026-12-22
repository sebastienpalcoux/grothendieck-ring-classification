"""Bessel bounds on the three inactive columns at conductor 120."""
import os
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultiquarterfull
import octmultisplit

SOURCE = Path(__file__).resolve().with_suffix(".cc")
COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "q 16 unit subgroup 32768",
    "Doubling 704 247296 31104 576",
]


def verify(prefix, src, previous):
    if not __debug__:
        raise SystemExit("Assertions required")
    with TemporaryDirectory() as folder:
        exe = Path(folder) / "quarterdouble"
        mask = Path(folder) / "full.mask"
        mask.write_bytes(previous)
        execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
                 str(SOURCE), "-o", str(exe)], check=True)
        p = execute([str(exe), str(prefix), str(src), str(mask)],
                    cwd=SOURCE.parent, stdout=PIPE, text=True, check=True)
        assert p.stdout.splitlines() == COUNTS, p.stdout


def run():
    src, previous = octmultiquarterfull.records()
    verify(octmultisplit.projection(), src, previous)
    print("Conductor 120. No denominator-four lift remains.")


if __name__ == "__main__":
    run()
