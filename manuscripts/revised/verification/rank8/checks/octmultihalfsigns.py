"""Half-integral columns at valuation seven."""
import os
from functools import lru_cache
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultiexception
import octmultisplit

SOURCE = Path(__file__).resolve().with_suffix(".cc")
COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "q 16 unit subgroup 32768",
    "Half 0 128",
    "Half 1 720",
    "Half 2 72",
    "Systems 4 8 2",
]


def verify(projections, records, mask, output, marks):
    if not __debug__:
        raise SystemExit("Assertions are required")
    with TemporaryDirectory() as folder:
        exe = Path(folder) / "octmultihalfsigns"
        execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
                 str(SOURCE), "-o", str(exe)], check=True)
        p = execute([str(exe), str(projections), str(records), str(mask), str(output), str(marks)],
                    cwd=SOURCE.parent, stdout=PIPE, text=True, check=True)
        assert p.stdout.splitlines() == COUNTS, p.stdout


@lru_cache(maxsize=1)
def _data():
    folder = TemporaryDirectory()
    output = Path(folder.name) / "halfsigns.bin"
    marks = Path(folder.name) / "halfsigns.mask"
    verify(octmultisplit.projection(), octmultiexception.records(),
           octmultiexception.supports(), output, marks)
    assert output.stat().st_size == 14*920
    assert marks.stat().st_size == 920
    return folder, output, marks


def records(j=0):
    assert j == 0
    return _data()[1]


def supports():
    return _data()[2]


def run():
    _data()
    print("Conductor 120. Bounded nonintegral first columns.")


if __name__ == "__main__":
    run()
