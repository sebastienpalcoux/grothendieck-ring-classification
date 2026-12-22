"""Common support groups at valuation seven in conductor 120."""
import os
from functools import lru_cache
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultisplit
import octmulticlip

SOURCE = Path(__file__).resolve().with_suffix(".cc")
COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "q 16 unit subgroup 32768",
    "Shapes 3 10",
    "Shapes 5 0",
    "Shapes 9 7",
    "Joined 5332 659",
    "Tags 3 323486 75024 15228 203726",
    "Tags 5 18221 0 7448 0",
    "Tags 9 785980 254067 153012 105000",
    "Table 3 45316 45316 45316 226080 7020 5760 59040 76832 75234 29741",
    "Table 9 105768 105768 117918 313041 0 0 164136 44028 60602 0",
    "Left 10000 728 738 1736225",
]


@lru_cache(maxsize=1)
def _data():
    if not __debug__:
        raise SystemExit("Assertions are required")
    src = octmultisplit.projection()
    signed = octmulticlip.records()
    old = octmulticlip.supports()
    folder = TemporaryDirectory()
    exe = Path(folder.name) / "octmultitag"
    dst = Path(folder.name) / "tag.bin"
    flags = Path(folder.name) / "tag.mask"
    shapes = Path(folder.name) / "tag.bits"
    execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
             str(SOURCE), "-o", str(exe)], check=True)
    p = execute([str(exe), str(src), str(signed), str(old), str(dst), str(flags), str(shapes)],
                cwd=SOURCE.parent, stdout=PIPE, text=True, check=True)
    assert p.stdout.splitlines() == COUNTS, p.stdout
    assert dst.stat().st_size == 14 * 1736225
    assert flags.stat().st_size == 1736225
    assert shapes.stat().st_size == 2 * 1736225
    return folder, dst, flags, shapes


def records(j=0):
    """Signed lifts referring to octmultisplit.projection()."""
    assert j == 0
    return _data()[1]


def supports(j=0):
    """One byte per signed lift. One for common, two for the other case, zero outside the test."""
    assert j == 0
    return _data()[2]


def shapes(j=0):
    """Each shape mask occupies two bytes, least significant byte first."""
    assert j == 0
    return _data()[3]


def run():
    records()
    print("Conductor 120. Checked the common support groups at valuation seven.")


if __name__ == "__main__":
    run()
