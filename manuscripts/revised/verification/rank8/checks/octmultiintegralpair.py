"""Conductor 120 at valuation seven, companion seven with integral first column."""
import os
from functools import lru_cache
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultiexception
import octmultihalfsigns
import octmultisplit

SOURCE = Path(__file__).resolve().with_suffix(".cc")
COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "q 16 unit subgroup 32768",
    "Lists 13 6 13",
    "Integral 464 72",
]


def verify(projections, records, mask, side, output):
    if not __debug__:
        raise SystemExit("Assertions are required")
    with TemporaryDirectory() as folder:
        exe = Path(folder) / "octmultiintegralpair"
        execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
                 str(SOURCE), "-o", str(exe)], check=True)
        p = execute([str(exe), str(projections), str(records), str(mask), str(side), str(output)],
                    cwd=SOURCE.parent, stdout=PIPE, text=True, check=True)
        assert p.stdout.splitlines() == COUNTS, p.stdout


@lru_cache(maxsize=1)
def _data():
    folder = TemporaryDirectory()
    output = Path(folder.name) / "residual.bin"
    verify(octmultisplit.projection(), octmultiexception.records(),
           octmultiexception.supports(), octmultihalfsigns.supports(), output)
    a = octmultihalfsigns.records().read_bytes()
    m = octmultihalfsigns.supports().read_bytes()
    assert len(a) == 14*len(m) == 14*920
    assert output.stat().st_size == 14*72
    assert output.read_bytes() == b"".join(a[14*i:14*i+14] for i, v in enumerate(m) if v == 3)
    return folder, output


def records(j=0):
    assert j == 0
    return _data()[1]


def run():
    _data()
    print("Conductor 120. Companion seven forces nonintegral first columns.")


if __name__ == "__main__":
    run()
