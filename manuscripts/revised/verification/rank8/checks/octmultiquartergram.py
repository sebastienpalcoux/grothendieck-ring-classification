"""Compressions of three regular groups at conductor 120."""
from functools import lru_cache
import os
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultiquarterequal
import octmultisplit

SOURCE = Path(__file__).resolve().with_suffix(".cc")
COUNTS = [
    'unit classes 32768 with odd projections 32768 reduction at eight 512',
    'q 16 unit subgroup 32768',
    'Matches 3028704 528864',
    'Gram 0 1556',
    'Gram 1 1556',
    'Gram 2 1556',
    'Gram 3 1556',
    'Gram 4 196',
    'Retained 1556 13 6'
]


def checkmask(data, previous):
    assert len(data) == len(previous) == 4576 and max(data) < 32
    assert sum(bool(v) for v in data) == 1556
    for k, line in enumerate(COUNTS[3:-1]):
        assert sum(1 for v in data if v & (1 << k)) == int(line.split()[-1])
    assert all(not v or old & 1 for v, old in zip(data, previous))
    return data


def verify(prefix, src, previous):
    if not __debug__:
        raise SystemExit("Assertions required")
    with TemporaryDirectory() as folder:
        exe = Path(folder)/"quartergram"
        dest = Path(folder)/"gram.mask"
        mask = Path(folder)/"equal.mask"
        mask.write_bytes(previous)
        execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
                 str(SOURCE), "-o", str(exe)], check=True)
        p = execute([str(exe), str(prefix), str(src), str(mask), str(dest)],
                    cwd=SOURCE.parent, stdout=PIPE, text=True, check=True)
        assert p.stdout.splitlines() == COUNTS, p.stdout
        return checkmask(dest.read_bytes(), previous)


@lru_cache(maxsize=1)
def records():
    src, previous = octmultiquarterequal.records()
    return src, verify(octmultisplit.projection(), src, previous)


def run():
    records()
    print("Conductor 120. At most 1556 denominator-four lifts remain on 13 projections.")


if __name__ == "__main__":
    run()
