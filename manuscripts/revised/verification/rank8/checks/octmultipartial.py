"""Complete the second column at valuation seven."""
import os
from functools import lru_cache
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultisplit
import octmultiproper

SOURCE = Path(__file__).resolve().with_suffix(".cc")
COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "q 16 unit subgroup 32768",
    "Partial 121 868",
    "Companion 3 0 463 4514 75768 3404 109862 63888",
    "Companion 6 0 80 406 480 0 16584 480",
    "Companion 7 792 319 5127 123380 11372 193612 120808",
    "Second 320850 219694 1764 152 241",
]


@lru_cache(maxsize=1)
def _data():
    if not __debug__:
        raise SystemExit("Assertions are required")
    src = octmultisplit.projection()
    signed = octmultiproper.records()
    flags = octmultiproper.supports()
    folder = TemporaryDirectory()
    exe = Path(folder.name) / "octmultipartial"
    dst = Path(folder.name) / "partial.bin"
    bits = Path(folder.name) / "partial.mask"
    execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
             str(SOURCE), "-o", str(exe)], check=True)
    p = execute([str(exe), str(src), str(signed), str(flags), str(dst), str(bits)],
                cwd=SOURCE.parent, stdout=PIPE, text=True, check=True)
    assert p.stdout.splitlines() == COUNTS, p.stdout
    assert dst.stat().st_size == 14 * 320850
    assert bits.stat().st_size == 1596662
    return folder, dst, bits


def records():
    """Lifts still allowing the second case, still numbered as in octmultisplit."""
    return _data()[1]


def supports():
    """Two for each retained lift, zero otherwise, in the original input."""
    return _data()[2]


def run():
    records()
    print("Conductor 120. Checked completions for the second denominator at valuation seven.")


if __name__ == "__main__":
    run()
