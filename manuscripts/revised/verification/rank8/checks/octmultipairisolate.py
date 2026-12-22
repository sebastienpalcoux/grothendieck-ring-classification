"""Separating the mixed pair at three, v2(D)=7."""
from functools import lru_cache
import os
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultipairdefects as prior
import octmultisplit

SOURCE = Path(__file__).resolve().with_suffix(".cc")

COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "q 16 unit subgroup 32768",
    "Universal 2048 131072 43008 0",
    "Mixed 4080 systems 864 lattices 5",
    "Case 0 2586",
    "Case 2 2176",
    "Case 7 96",
    "Retained 4858 52 29 27",
]


@lru_cache(maxsize=1)
def _data():
    if not __debug__:
        raise SystemExit("Assertions are required")
    sources = (octmultisplit.projection(), prior.records(), prior.supports(), prior.cases())
    folder = TemporaryDirectory()
    path = Path(folder.name)
    exe, dst, mask = path/"isolate", path/"isolate.bin", path/"isolate.mask"
    kind = path/"isolate.kind"
    execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
             str(SOURCE), "-o", str(exe)], check=True)
    p = execute([str(exe), *map(str, sources), str(dst), str(mask), str(kind)],
                cwd=SOURCE.parent, stdout=PIPE, text=True, check=True)
    assert p.stdout.splitlines() == COUNTS, p.stdout
    assert dst.stat().st_size == 14*4858
    flags = mask.read_bytes()
    assert len(flags) == 4858 and flags.count(64) == 966
    raw = kind.read_bytes()
    assert len(raw) == 4858
    assert [raw.count(k) for k in range(8)] == [2586, 0, 2176, 0, 0, 0, 0, 96]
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
    import octmultisevenforty
    import octmultiquarterthird
    assert totals(octmultisplit.projection(), octmultisevenforty.records(),
                  octmultiquarterthird.records(), records()) == (15830, 130, 57, 57)
    print("Conductor 120. Separation at three leaves 4858 lifts on the paired list.")


if __name__ == "__main__":
    run()
