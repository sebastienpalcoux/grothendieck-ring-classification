"""The denominator-eight alternative with loss, at valuation seven."""
from functools import lru_cache
import os
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultilossclose
import octmultisplit

SOURCE = Path(__file__).resolve().with_suffix(".cc")
COUNTS = [
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "q 16 unit subgroup 32768",
    "Adjoint 27 50",
    "Companion 3 5056 22 170 4430 912 912 0",
    "Companion 7 10192 28 350 8160 0 0 0",
    "Second 125372 912 1581 251 123",
]


def verify(prefix, records, flags, output):
    if not __debug__:
        raise SystemExit("Assertions required")
    with TemporaryDirectory() as folder:
        exe = Path(folder)/SOURCE.stem
        execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
                 str(SOURCE), "-o", str(exe)], check=True)
        p = execute(list(map(str, (exe, prefix, records, flags, output))),
                    cwd=SOURCE.parent, stdout=PIPE, text=True, check=True)
        assert p.stdout.splitlines() == COUNTS, p.stdout
    assert output.stat().st_size == 14*125372


@lru_cache(maxsize=1)
def _data():
    folder = TemporaryDirectory()
    output = Path(folder.name)/'lossadj.bin'
    p = octmultilossclose
    verify(octmultisplit.projection(), p.records(), p.flags(), output)
    return folder, output


def records(j=0):
    assert j == 0
    return _data()[1]


def run():
    records()
    print("Conductor 120. Two half masses with loss, 912 left, 125372 signed lifts in all.")


if __name__ == "__main__":
    run()
