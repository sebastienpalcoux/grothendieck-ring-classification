"""Disjoint supports at binary indices two and three."""
import os
from functools import lru_cache
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultiexception as prior
import octmultisplit

SOURCE = Path(__file__).resolve().with_suffix(".cc")
COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "q 16 unit subgroup 32768",
    "Checks 8 22 0 0 1136 808",
    "Second 15802 171 19 30",
]


@lru_cache(maxsize=1)
def _data():
    if not __debug__:
        raise SystemExit("Assertions are required")
    sources = (octmultisplit.projection(), prior.branches()[0])
    folder = TemporaryDirectory()
    path = Path(folder.name)
    exe, dst = path/"disjoint", path/"disjoint.bin"
    execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
             str(SOURCE), "-o", str(exe)], check=True)
    p = execute([str(exe), *map(str, sources), str(dst)],
                cwd=SOURCE.parent, stdout=PIPE, text=True, check=True)
    assert p.stdout.splitlines() == COUNTS, p.stdout
    assert dst.stat().st_size == 14*15802
    return folder, dst


def records(j=0):
    assert j == 0
    return _data()[1]


def run():
    import octmultilossclose
    import octmultipairnine
    import octmultihalfsigns
    from octmultibranches import totals
    assert totals(octmultisplit.projection(), octmultilossclose.records(),
                  octmultipairnine.records(), records(),
                  octmultihalfsigns.records()) == (180948, 2063, 295, 213)
    print("Conductor 120. At most 15802 lifts remain for disjoint supports at (2,3).")


if __name__ == "__main__":
    run()
