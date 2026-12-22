"""Two denominators for the further pairs at valuation seven."""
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
    "Classes 527",
    "q 16 unit subgroup 32768",
    "Pair 3 64554 26142 54642 64554 31710 2448 30396 64554 64554",
    "Pair 9 181300 0 63988 180292 48772 58816 73712 180292 181156",
    "Pair 10 129008 0 32824 126680 48076 37744 43188 126680 126680",
    "Surviving 359 1992 548 327 372390",
]


@lru_cache(maxsize=1)
def _data():
    if not __debug__:
        raise SystemExit("Assertions are required")
    src = octmultisplit.projection()
    signed = octmultiproper.records()
    flags = octmultiproper.supports()
    folder = TemporaryDirectory()
    exe = Path(folder.name) / "octmultipairsieve"
    dst = Path(folder.name) / "sieve.bin"
    bits = Path(folder.name) / "sieve.mask"
    execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
             str(SOURCE), "-o", str(exe)], check=True)
    p = execute([str(exe), str(src), str(signed), str(flags), str(dst), str(bits)],
                cwd=SOURCE.parent, stdout=PIPE, text=True, check=True)
    assert p.stdout.splitlines() == COUNTS, p.stdout
    assert dst.stat().st_size == 14 * 372390
    assert bits.stat().st_size == 372390
    return folder, dst, bits


def records():
    """Lifts of the three pairs, still numbered as in octmultisplit."""
    return _data()[1]


def supports():
    """Bit 0 for smaller groups, 1+n/4 for eight, 5 for denominator eight."""
    return _data()[2]


def run():
    records()
    print("Conductor 120. Checked the further pairs at valuation seven.")


if __name__ == "__main__":
    run()
