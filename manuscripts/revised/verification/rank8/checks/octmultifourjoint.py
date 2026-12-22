"""Joint local tests on two half masses among four active modes."""
import os
from functools import lru_cache
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultifourpure
import octmultisplit
import octmultitwins

SOURCE = Path(__file__).resolve().with_suffix(".cc")
LENGTH = 13724
COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "q 16 unit subgroup 32768",
    "Unequal 3 304 240",
    "Unequal 6 216 72",
    "Unequal 7 792 0",
    "Shape 3 042 240",
    "Shape 3 044 48",
    "Shape 3 048 240",
    "Shape 6 044 72",
    "Ending 13724 262 112 42",
]


def verify(prefix, base, src, mask, dst, flags):
    if not __debug__:
        raise SystemExit("Assertions required")
    with TemporaryDirectory() as folder:
        exe = Path(folder) / "octmultifourjoint"
        execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
                 str(SOURCE), "-o", str(exe)], check=True)
        p = execute([str(exe), str(prefix), str(base), str(src), str(mask),
                     str(dst), str(flags)], cwd=SOURCE.parent,
                    stdout=PIPE, text=True, check=True)
        assert p.stdout.splitlines() == COUNTS, p.stdout
        assert dst.stat().st_size == LENGTH*14 and flags.stat().st_size == LENGTH


@lru_cache(maxsize=1)
def _data():
    folder = TemporaryDirectory()
    records = Path(folder.name)/"fourjoint.bin"
    bits = Path(folder.name)/"fourjoint.mask"
    verify(octmultisplit.projection(), octmultitwins.records(),
           octmultifourpure.records(), octmultifourpure.flags(), records, bits)
    return folder, records, bits


def records(j=0):
    assert j == 0
    return _data()[1]


def flags():
    return _data()[2]


def run():
    from octmultibranches import totals
    import octmultisevenshift
    import octmultipairbalanced
    assert totals(octmultisplit.projection(), octmultisevenshift.records(),
                  records(), octmultipairbalanced.records()) == (31378, 409, 168, 96)
    print("Conductor 120. The joint adjoint test leaves 13724 four-mode lifts.")


if __name__ == "__main__":
    run()
