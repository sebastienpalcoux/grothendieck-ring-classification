"""Smaller groups at valuation seven in conductor 120."""
import os
from functools import lru_cache
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultisplit
import octmultimirrorbound

SOURCE = Path(__file__).resolve().with_suffix(".cc")
COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "q 16 unit subgroup 32768",
    "Dual 382 43",
    "Shapes 3 192 192 : 28",
    "Shapes 3 192 196 : 7",
    "Shapes 3 192 200 : 6",
    "Shapes 3 196 196 : 10",
    "Shapes 3 196 200 : 10",
    "Shapes 3 196 204 : 10",
    "Shapes 5 6 6 102 : 4",
    "Shapes 10 36 36 : 1",
    "Shapes 10 36 40 : 1",
    "Shapes 10 36 44 : 1",
    "Choices 3 4692 83244 0 0 0 0 90048",
    "Choices 5 45648 0 0 0 0 0 0",
    "Choices 10 0 0 0 0 0 51840 0",
]


@lru_cache(maxsize=1)
def _data():
    if not __debug__:
        raise SystemExit("Assertions are required")
    src = octmultisplit.projection()
    signed = octmultimirrorbound.records()
    flags = octmultimirrorbound.supports()
    folder = TemporaryDirectory()
    exe = Path(folder.name) / "octmultidual"
    dst = Path(folder.name) / "dual.dat"
    execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
             str(SOURCE), "-o", str(exe)], check=True)
    p = execute([str(exe), str(src), str(signed), str(flags), str(dst)],
                cwd=SOURCE.parent, stdout=PIPE, text=True, check=True)
    assert p.stdout.splitlines() == COUNTS, p.stdout
    assert dst.stat().st_size == 2920823
    return folder, dst


def choices():
    """One family mask per signed lift of octmultimirrorbound."""
    return _data()[1]


def run():
    choices()
    print("Conductor 120. Checked signatures on the smaller groups at valuation seven.")


if __name__ == "__main__":
    run()
