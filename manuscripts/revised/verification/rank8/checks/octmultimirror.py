"""Common supports at valuation seven in conductor 120."""
import os
from functools import lru_cache
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultisplit

SOURCE = Path(__file__).resolve().with_suffix(".cc")
COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "q 16 unit subgroup 32768",
    "Mirror 2166 363",
    "Signature lists 187",
    "Supports 3 490656 417312 403440 20952 225456 157032 0",
    "Supports 5 262372 256012 62504 45648 16856 0 0",
    "Supports 9 118784 114096 114096 0 114096 0 0",
    "Supports 10 77048 59448 59448 51840 7608 0 0",
    "Mirror left 14591 787 1028 3256231",
]


@lru_cache(maxsize=1)
def _data():
    if not __debug__:
        raise SystemExit("Assertions are required")
    src = octmultisplit.projection()
    signed = octmultisplit.records()
    folder = TemporaryDirectory()
    exe = Path(folder.name) / "octmultimirror"
    dst = Path(folder.name) / "mirror.bin"
    flags = Path(folder.name) / "mirror.dat"
    execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
             str(SOURCE), "-o", str(exe)], check=True)
    p = execute([str(exe), str(src), str(signed), str(dst), str(flags)],
                cwd=SOURCE.parent, stdout=PIPE, text=True, check=True)
    assert p.stdout.splitlines() == COUNTS, p.stdout
    assert dst.stat().st_size == 14 * 3256231
    assert flags.stat().st_size == 3256231
    return folder, dst, flags


def records(j=0):
    """Signed lifts referring to octmultisplit.projection()."""
    assert j == 0
    return _data()[1]


def supports(j=0):
    """One byte per signed lift. Zero if the lift was outside the test."""
    assert j == 0
    return _data()[2]


def run():
    records()
    print("Conductor 120. Checked the common supports at valuation seven.")


if __name__ == "__main__":
    run()
