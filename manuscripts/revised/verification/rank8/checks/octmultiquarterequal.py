"""Equal positive valuations at conductor 120."""
from functools import lru_cache
import os
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultiquartermatch
import octmultisplit

SOURCE = Path(__file__).resolve().with_suffix(".cc")
COUNTS = [
    'unit classes 32768 with odd projections 32768 reduction at eight 512',
    'q 16 unit subgroup 32768',
    'Equal 4 3284 3028704',
    'Equal 8 1912 46648',
    'Retained 3424 16 8'
]


def checkmask(data, previous):
    assert len(data) == len(previous) == 4576 and max(data) < 4
    assert sum(bool(v) for v in data) == 3424
    for k, line in enumerate(COUNTS[2:-1]):
        assert sum(1 for v in data if v & (1 << k)) == int(line.split()[-2])
        assert all(not (v & (1 << k)) or old & (1 << (1+2*k))
                   for v, old in zip(data, previous))
    return data


def verify(prefix, src, previous):
    if not __debug__:
        raise SystemExit("Assertions required")
    with TemporaryDirectory() as folder:
        exe = Path(folder)/"quarterequal"
        dest = Path(folder)/"equal.mask"
        mask = Path(folder)/"match.mask"
        mask.write_bytes(previous)
        execute([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
                 str(SOURCE), "-o", str(exe)], check=True)
        p = execute([str(exe), str(prefix), str(src), str(mask), str(dest)],
                    cwd=SOURCE.parent, stdout=PIPE, text=True, check=True)
        assert p.stdout.splitlines() == COUNTS, p.stdout
        return checkmask(dest.read_bytes(), previous)


@lru_cache(maxsize=1)
def records():
    src, previous = octmultiquartermatch.records()
    return src, verify(octmultisplit.projection(), src, previous)


def run():
    records()
    print("Conductor 120. At denominator four only (0,4,4) and (0,8,8) remain.")


if __name__ == "__main__":
    run()
