"""Two half masses with a loss at five, at valuation seven."""
import os
from functools import lru_cache
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultithreefinish
import octmultisplit

SOURCE = Path(__file__).resolve().with_suffix(".cc")
COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "q 16 unit subgroup 32768",
    "Profiles 169 355 188",
    "Loss 3 12192 10368 10142 2196 1152 0 3904 0",
    "Loss 7 10836 5200 17052 0 2760 0 7432 0",
    "Remaining 184666 1829 309 221",
]


def verify(projections, records, output, masks):
    if not __debug__:
        raise SystemExit("Assertions are required")
    with TemporaryDirectory() as folder:
        exe = Path(folder) / SOURCE.stem
        execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
                 str(SOURCE), "-o", str(exe)], check=True)
        p = execute([str(exe), str(projections), str(records), str(output), str(masks)],
                    cwd=SOURCE.parent, stdout=PIPE, text=True, check=True)
        assert p.stdout.splitlines() == COUNTS, p.stdout


@lru_cache(maxsize=1)
def _data():
    folder = TemporaryDirectory()
    output = Path(folder.name) / "losspair.bin"
    masks = Path(folder.name) / "losspair.flags"
    verify(octmultisplit.projection(), octmultithreefinish.records(), output, masks)
    assert output.stat().st_size == 14*184666
    assert masks.stat().st_size == 184666
    return folder, output, masks


def records(j=0):
    assert j == 0
    return _data()[1]


def flags(j=0):
    assert j == 0
    return _data()[2]


def run():
    records()
    print("Conductor 120. Two half masses with loss, 184666 signed lifts in all.")


if __name__ == "__main__":
    run()
