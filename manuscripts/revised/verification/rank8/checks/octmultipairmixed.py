"""Weighted mixed powers for two further pairs at valuation seven."""
import os
from functools import lru_cache
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultipairnine as prior
import octmultisplit

SOURCE = Path(__file__).resolve().with_suffix(".cc")
COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "q 16 unit subgroup 32768",
    "Universal 2048 131072 43008 0",
    "Supports 21368 2476 10348",
    "Left 15974 185 84 68",
]


@lru_cache(maxsize=1)
def _data():
    if not __debug__:
        raise SystemExit("Assertions are required")
    sources = (octmultisplit.projection(), prior.records(), prior.supports())
    folder = TemporaryDirectory()
    path = Path(folder.name)
    exe, dst, mask = path/"mixed", path/"mixed.bin", path/"mixed.mask"
    execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
             str(SOURCE), "-o", str(exe)], check=True)
    p = execute([str(exe), *map(str, sources), str(dst), str(mask)],
                cwd=SOURCE.parent, stdout=PIPE, text=True, check=True)
    assert p.stdout.splitlines() == COUNTS, p.stdout
    assert dst.stat().st_size == 14*15974
    flags = mask.read_bytes()
    assert len(flags) == 15974 and flags.count(64) == 3150
    return folder, dst, mask


def records(j=0):
    assert j == 0
    return _data()[1]


def supports(j=0):
    assert j == 0
    return _data()[2]


def run():
    import octmultilossq
    import octmultidisjointangle
    import octmultiintegralpair
    from octmultibranches import totals
    assert totals(octmultisplit.projection(), octmultilossq.records(), records(),
                  octmultidisjointangle.records(), octmultiintegralpair.records()
                  ) == (152974, 1901, 290, 192)
    print("Conductor 120. Weighted mixed powers leave 15974 lifts.")


if __name__ == "__main__":
    run()
