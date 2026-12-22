"""The two denominators at valuation seven in conductor 120."""
import os
from functools import lru_cache
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultisplit
import octmultisymmetric

SOURCE = Path(__file__).resolve().with_suffix(".cc")
COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "q 16 unit subgroup 32768",
    "Common 7405 5332",
    "Restricted 996 526 1764",
    "Clip 3 488128 256944 0 49968 76136 105080 104532 39168 218954 0",
    "Clip 6 61955 24756 0 11776 4496 20927 10773 9616 7448 0",
    "Clip 7 1263868 518348 0 293728 87144 364648 527968 71144 258012 792",
    "Left 11208 731 855 2050407",
]


@lru_cache(maxsize=1)
def _data():
    if not __debug__:
        raise SystemExit("Assertions are required")
    src = octmultisplit.projection()
    signed = octmultisymmetric.records()
    folder = TemporaryDirectory()
    exe = Path(folder.name) / "octmulticlip"
    dst = Path(folder.name) / "clip.bin"
    flags = Path(folder.name) / "clip.mask"
    execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
             str(SOURCE), "-o", str(exe)], check=True)
    p = execute([str(exe), str(src), str(signed), str(dst), str(flags)],
                cwd=SOURCE.parent, stdout=PIPE, text=True, check=True)
    assert p.stdout.splitlines() == COUNTS, p.stdout
    assert dst.stat().st_size == 14 * 2050407
    assert flags.stat().st_size == 2050407
    return folder, dst, flags


def records(j=0):
    """Signed lifts referring to octmultisplit.projection()."""
    assert j == 0
    return _data()[1]


def supports(j=0):
    """One byte per signed lift. One for common, two for the other case, zero outside the test."""
    assert j == 0
    return _data()[2]


def run():
    records()
    print("Conductor 120. Checked the two denominators at valuation seven.")


if __name__ == "__main__":
    run()
