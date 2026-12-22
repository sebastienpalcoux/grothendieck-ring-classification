"""Balanced primitive phases on the pair (2,7), at v2(D)=7."""
from functools import lru_cache
import os
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultipairpeak as prior
import octmultisplit

SOURCE = Path(__file__).resolve().with_suffix(".cc")


COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "q 16 unit subgroup 32768",
    "Universal 2048 131072 43008 0",
    "Integral attempt 2706 7 398 2598",
    "Other profiles 1542",
    "Retained 9334 73 40 34",
]


@lru_cache(maxsize=1)
def _data():
    if not __debug__:
        raise SystemExit("Assertions are required")
    sources = (octmultisplit.projection(), prior.records(), prior.supports(), prior.cases())
    folder = TemporaryDirectory()
    path = Path(folder.name)
    exe, dst, mask = path/"balanced", path/"balanced.bin", path/"balanced.mask"
    kind = path/"balanced.kind"
    execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
             str(SOURCE), "-o", str(exe)], check=True)
    p = execute([str(exe), *map(str, sources), str(dst), str(mask), str(kind)],
                cwd=SOURCE.parent, stdout=PIPE, text=True, check=True)
    assert p.stdout.splitlines() == COUNTS, p.stdout
    assert dst.stat().st_size == 14*9334
    flags = mask.read_bytes()
    assert len(flags) == 9334 and flags.count(64) == 1986
    raw = kind.read_bytes()
    assert len(raw) == 9334
    assert [raw.count(k) for k in range(8)] == [3606, 0, 1552, 0, 3456, 0, 624, 96]
    return folder, dst, mask, kind


def records(j=0):
    assert j == 0
    return _data()[1]


def supports(j=0):
    assert j == 0
    return _data()[2]


def cases(j=0):
    assert j == 0
    return _data()[3]


def run():
    from octmultibranches import totals
    import octmultifourmodes
    import octmultisevenlead
    import octmultiphaseorbits
    n = totals(octmultisplit.projection(), octmultisevenlead.records(),
               octmultifourmodes.records(), records(), octmultiphaseorbits.records())
    assert n == (43614, 623, 194, 111)
    print("Conductor 120. The balanced profiles leave 9334 lifts.")


if __name__ == "__main__":
    run()
