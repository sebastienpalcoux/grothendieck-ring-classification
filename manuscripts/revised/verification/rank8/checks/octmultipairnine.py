"""Mixed powers for the further pair (2,7) at valuation seven."""
import os
from functools import lru_cache
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultipairwhole as prior
import octmultisplit

SOURCE = Path(__file__).resolve().with_suffix(".cc")
COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "q 16 unit subgroup 32768",
    "Mixed 47834 209 35 6",
    "Left 24518 222 86 73",
]


@lru_cache(maxsize=1)
def _data():
    if not __debug__:
        raise SystemExit("Assertions are required")
    sources = (octmultisplit.projection(), prior.records(), prior.supports())
    folder = TemporaryDirectory()
    path = Path(folder.name)
    exe, dst, mask = path/"nine", path/"nine.bin", path/"nine.mask"
    execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
             str(SOURCE), "-o", str(exe)], check=True)
    p = execute([str(exe), *map(str, sources), str(dst), str(mask)],
                cwd=SOURCE.parent, stdout=PIPE, text=True, check=True)
    assert p.stdout.splitlines() == COUNTS, p.stdout
    assert dst.stat().st_size == 14*24518
    flags = mask.read_bytes()
    assert len(flags) == 24518 and flags.count(64) == 3150
    return folder, dst, mask


def records(j=0):
    assert j == 0
    return _data()[1]


def supports(j=0):
    assert j == 0
    return _data()[2]


def run():
    records()
    import octmultilossclose
    import octmultiexception
    import octmultihalfsigns
    from octmultibranches import totals
    three, seven = octmultiexception.branches()
    assert seven.read_bytes() == octmultihalfsigns.records().read_bytes()
    assert totals(octmultisplit.projection(), octmultilossclose.records(), records(),
                  three, seven) == (182084, 2065, 295, 213)
    print("Conductor 120. Excluded the two groups at active indices (2,7).")


if __name__ == "__main__":
    run()
