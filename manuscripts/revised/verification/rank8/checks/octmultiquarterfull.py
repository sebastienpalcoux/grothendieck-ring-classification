"""Saturation of the signed coset sums at conductor 120."""
from functools import lru_cache
import os
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultiquartergram
import octmultisplit

SOURCE = Path(__file__).resolve().with_suffix(".cc")
COUNTS = [
    'unit classes 32768 with odd projections 32768 reduction at eight 512',
    'q 16 unit subgroup 32768',
    'Matches 528864 247296',
    'Full 0 704',
    'Full 1 704',
    'Full 2 704',
    'Full 3 704',
    'Retained 704 6 3',
]


def checkmask(data, previous):
    assert len(data) == len(previous) == 4576 and max(data) < 16
    assert sum(bool(v) for v in data) == 704
    for k, line in enumerate(COUNTS[3:-1]):
        assert sum(1 for v in data if v & (1 << k)) == int(line.split()[-1])
    assert all(not (v & ~old) for v, old in zip(data, previous))
    return data


def verify(prefix, src, previous):
    if not __debug__:
        raise SystemExit("Assertions required")
    with TemporaryDirectory() as folder:
        exe = Path(folder)/"quarterfull"
        dest = Path(folder)/"full.mask"
        mask = Path(folder)/"gram.mask"
        mask.write_bytes(previous)
        execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
                 str(SOURCE), "-o", str(exe)], check=True)
        p = execute([str(exe), str(prefix), str(src), str(mask), str(dest)],
                    cwd=SOURCE.parent, stdout=PIPE, text=True, check=True)
        assert p.stdout.splitlines() == COUNTS, p.stdout
        return checkmask(dest.read_bytes(), previous)


@lru_cache(maxsize=1)
def records():
    src, previous = octmultiquartergram.records()
    return src, verify(octmultisplit.projection(), src, previous)


def run():
    records()
    print("Conductor 120. At most 704 denominator-four lifts remain on six projections.")


if __name__ == "__main__":
    run()
