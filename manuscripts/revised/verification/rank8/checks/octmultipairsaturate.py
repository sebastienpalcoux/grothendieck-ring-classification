"""Gram equalities on the further pairs at valuation seven."""
import os
from functools import lru_cache
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultipairregular as prior
import octmultisplit

SOURCE = Path(__file__).resolve().with_suffix(".cc")
COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "q 16 unit subgroup 32768",
    "Pair 3 11468 18484 444",
    "Pair 9 17056 53950 2706",
    "Pair 10 27896 15292 0",
    "Gram 1124 102 90876 537 172 135",
]


@lru_cache(maxsize=1)
def _data():
    if not __debug__:
        raise SystemExit("Assertions are required")
    sources = (octmultisplit.projection(), prior.records())
    folder = TemporaryDirectory()
    path = Path(folder.name)
    exe, dst, mask = path/"gram", path/"gram.bin", path/"gram.mask"
    execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
             str(SOURCE), "-o", str(exe)], check=True)
    p = execute([str(exe), *map(str, sources), str(dst), str(mask)],
                cwd=SOURCE.parent, stdout=PIPE, text=True, check=True)
    assert p.stdout.splitlines() == COUNTS, p.stdout
    assert dst.stat().st_size == 14*90876
    flags = mask.read_bytes()
    assert len(flags) == 90876 and flags.count(1) == 87726 and flags.count(2) == 3150
    return folder, dst, mask


def records(j=0):
    assert j == 0
    return _data()[1]


def supports(j=0):
    assert j == 0
    return _data()[2]


def run():
    records()
    import octmultilossangle
    import octmultiexception
    from octmultibranches import totals
    assert totals(octmultisplit.projection(), octmultilossangle.records(), records(),
                  *octmultiexception.branches()) == (277832, 2502, 385, 309)
    print("Conductor 120. Checked Gram equalities on the three further pairs.")


if __name__ == "__main__":
    run()
