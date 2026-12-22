"""Matching both integral supports on the further pairs at valuation seven."""
import os
from functools import lru_cache
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultipairsaturate as prior
import octmultisplit

SOURCE = Path(__file__).resolve().with_suffix(".cc")
COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "q 16 unit subgroup 32768",
    "Universal 2048 131072 43008 0",
    "Pair 3 18484 18484 8092 7948 8028 0 8092 7708 3456 444",
    "Pair 9 53950 53950 47834 0 47834 0 45274 32458 47834 2706",
    "Pair 10 15292 13468 13276 13004 8804 7780 10332 10380 13276 0",
    "Form 60 8 0",
    "Form 84 8 0",
    "Both 570 182 74 13164 72352 391 119 100",
]


@lru_cache(maxsize=1)
def _data():
    if not __debug__:
        raise SystemExit("Assertions are required")
    sources = (octmultisplit.projection(), prior.records(), prior.supports())
    folder = TemporaryDirectory()
    path = Path(folder.name)
    exe, dst, mask = path/"whole", path/"whole.bin", path/"whole.mask"
    execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
             str(SOURCE), "-o", str(exe)], check=True)
    p = execute([str(exe), *map(str, sources), str(dst), str(mask)],
                cwd=SOURCE.parent, stdout=PIPE, text=True, check=True)
    assert p.stdout.splitlines() == COUNTS, p.stdout
    assert dst.stat().st_size == 14*72352
    flags = mask.read_bytes()
    assert len(flags) == 72352 and flags.count(64) == 3150
    return folder, dst, mask


def records(j=0):
    assert j == 0
    return _data()[1]


def supports(j=0):
    assert j == 0
    return _data()[2]


def run():
    records()
    import octmultilosstags
    import octmultiexception
    from octmultibranches import totals
    assert totals(octmultisplit.projection(), octmultilosstags.records(), records(),
                  *octmultiexception.branches()) == (233296, 2238, 314, 236)
    print("Conductor 120. Matched both integral supports on the three further pairs.")


if __name__ == "__main__":
    run()
