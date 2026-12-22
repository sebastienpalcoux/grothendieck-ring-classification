"""Joint local tests on two half masses among four active modes."""
import os
from functools import lru_cache
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultifouravoid
import octmultisplit
import octmultitwins

SOURCE = Path(__file__).resolve().with_suffix(".cc")
LENGTH = 11648
COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "q 16 unit subgroup 32768",
    "Mask 12 708 708 0 0 0 0 0",
    "Mask 60 772 772 772 772 772 772 708",
    "Mask 68 156 156 0 0 0 0 0",
    "Mask 102 156 156 156 156 156 156 0",
    "Mask 204 2016 2016 2016 2016 400 0 0",
    "Signs 45 708",
    "Signs 55 708",
    "Common 708 14 2 4",
    "Total 11648 247 100 34",
]


def verify(prefix, base, src, mask, dst, flags):
    if not __debug__:
        raise SystemExit("Assertions required")
    with TemporaryDirectory() as folder:
        exe = Path(folder) / "octmultifourgroups"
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
    records = Path(folder.name)/"fourgroups.bin"
    bits = Path(folder.name)/"fourgroups.mask"
    verify(octmultisplit.projection(), octmultitwins.records(),
           octmultifouravoid.records(), octmultifouravoid.flags(), records, bits)
    return folder, records, bits


def records(j=0):
    assert j == 0
    return _data()[1]


def flags():
    return _data()[2]


@lru_cache(maxsize=1)
def combined():
    from octmultifourmesh import halves, quarters
    prefix = halves(records(), flags())
    assert len(prefix) == 708*14
    out = Path(_data()[0].name)/"combined.bin"
    out.write_bytes(prefix + quarters().read_bytes())
    return out


def run():
    from octmultibranches import totals
    import octmultisevenbits
    import octmultipairtransport
    assert totals(octmultisplit.projection(), octmultisevenbits.records(),
                  combined(), octmultipairtransport.records()) == (25140, 231, 83, 81)
    print("Conductor 120. The common support leaves 708 lifts with two half masses.")


if __name__ == "__main__":
    run()
