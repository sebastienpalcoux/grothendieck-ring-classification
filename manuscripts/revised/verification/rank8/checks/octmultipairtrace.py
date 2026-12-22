"""Odd Weyl compression on (2,7), v2(D)=7."""
from functools import lru_cache
import os
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultipairtworanks as prior
import octmultisplit

SOURCE = Path(__file__).resolve().with_suffix(".cc")
COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "q 16 unit subgroup 32768",
    "Pair 3 0 444 0",
    "Pair 9 0 180 294",
    "Pair 9 8 48 0",
    "Projection 672 10 5 5",
]


@lru_cache(maxsize=1)
def _data():
    if not __debug__:
        raise SystemExit("Assertions are required")
    sources = (octmultisplit.projection(), prior.records(), prior.supports())
    folder = TemporaryDirectory()
    path = Path(folder.name)
    exe, dst, mask = path/"trace", path/"trace.bin", path/"trace.mask"
    execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
             str(SOURCE), "-o", str(exe)], check=True)
    p = execute([str(exe), *map(str, sources), str(dst), str(mask)],
                cwd=SOURCE.parent, stdout=PIPE, text=True, check=True)
    assert p.stdout.splitlines() == COUNTS, p.stdout
    assert dst.stat().st_size == 14*672
    flags = mask.read_bytes()
    assert len(flags) == 672 and flags.count(64) == 672
    return folder, dst, mask


def records(j=0):
    assert j == 0
    return _data()[1]


def supports(j=0):
    assert j == 0
    return _data()[2]


def run():
    from octmultibranches import totals
    import octmultisevenend
    import octmultiquarterlarge
    assert totals(octmultisplit.projection(), octmultisevenend.records(),
                  octmultiquarterlarge.records(), records()) == (4936, 36, 16, 15)
    print("Conductor 120. The odd Weyl compression leaves 672 lifts.")


if __name__ == "__main__":
    run()
