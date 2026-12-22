"""Removing (3,7) at five, v2(D)=7."""
from functools import lru_cache
import os
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultipairisolate as prior
import octmultisplit

SOURCE = Path(__file__).resolve().with_suffix(".cc")

COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "q 16 unit subgroup 32768",
    "Universal 2048 131072 43008 0",
    "Mixed 8 1",
    "Five 2272 472 5 1139904",
    "Pair 3 2064",
    "Pair 9 522",
    "Retained 2586 27 12 14",
]


@lru_cache(maxsize=1)
def _data():
    if not __debug__:
        raise SystemExit("Assertions are required")
    sources = (octmultisplit.projection(), prior.records(), prior.supports(), prior.cases())
    folder = TemporaryDirectory()
    path = Path(folder.name)
    exe, dst, mask = path/"five", path/"five.bin", path/"five.mask"
    execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
             str(SOURCE), "-o", str(exe)], check=True)
    p = execute([str(exe), *map(str, sources), str(dst), str(mask)],
                cwd=SOURCE.parent, stdout=PIPE, text=True, check=True)
    assert p.stdout.splitlines() == COUNTS, p.stdout
    assert dst.stat().st_size == 14*2586
    flags = mask.read_bytes()
    assert len(flags) == 2586 and flags.count(64) == 966
    return folder, dst, mask


def records(j=0):
    assert j == 0
    return _data()[1]


def supports(j=0):
    assert j == 0
    return _data()[2]


def run():
    from octmultibranches import totals
    import octmultisevenforty
    import octmultiquarterthird
    assert totals(octmultisplit.projection(), octmultisevenforty.records(),
                  octmultiquarterthird.records(), records()) == (13558, 105, 42, 44)
    print("Conductor 120. Contact at five leaves 2586 lifts on the paired list.")


if __name__ == "__main__":
    run()
