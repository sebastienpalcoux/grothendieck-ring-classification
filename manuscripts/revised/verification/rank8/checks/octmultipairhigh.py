"""Local denominators on (2,3), v2(D)=7."""
from functools import lru_cache
import os
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultipairtrace as prior
import octmultisplit

SOURCE = Path(__file__).resolve().with_suffix(".cc")
COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "q 16 unit subgroup 32768",
    "Universal 2048 131072 43008 0",
    "Options 19404 15 36 36",
    "Profile 8 0 -14 24 108 0",
    "Profile 8 8 -14 32 108 108",
    "Profile 8 8 -10 28 120 24",
    "Profile 8 8 -10 32 108 12",
    "Within pair 144 4 2 2",
]


@lru_cache(maxsize=1)
def _data():
    if not __debug__:
        raise SystemExit("Assertions are required")
    sources = (octmultisplit.projection(), prior.records(), prior.supports())
    folder = TemporaryDirectory()
    path = Path(folder.name)
    exe, dst, mask = path/"high", path/"high.bin", path/"high.mask"
    execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
             str(SOURCE), "-o", str(exe)], check=True)
    p = execute([str(exe), *map(str, sources), str(dst), str(mask)],
                cwd=SOURCE.parent, stdout=PIPE, text=True, check=True)
    assert p.stdout.splitlines() == COUNTS, p.stdout
    assert dst.stat().st_size == 14*144
    flags = mask.read_bytes()
    assert len(flags) == 144 and flags.count(64) == 144
    return folder, dst, mask


def records(j=0):
    assert j == 0
    return _data()[1]


def supports(j=0):
    assert j == 0
    return _data()[2]


def run():
    from octmultipairlists import count
    import octmultisplit, octmultipairtrace
    assert count(octmultisplit.projection(), octmultipairtrace.records(),
                 records(), None, None) == (372, 7, 5, 5)
    records()
    print("Conductor 120. Local denominators leave 144 lifts at (2,3).")


if __name__ == "__main__":
    run()
